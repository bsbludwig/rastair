# CI/CD on GitHub Actions

| Workflow | Trigger | What it does |
| --- | --- | --- |
| [`ci.yml`](workflows/ci.yml) | push to `main`, any pull request | `toolchain-pins`, `fmt`, `clippy`, `test`, `external-tools` (all parallel) |
| [`release.yml`](workflows/release.yml) | push of a `v*` tag | runs CI, builds+signs Linux/macOS binaries, uploads to S3 + GitHub Releases, pushes the Docker image, rebuilds and deploys the docs site |

`release.yml` can also be started manually from the Actions tab (**Run workflow**)
with a tag name. In that mode it builds and notarizes everything but **skips**
the whole `publish` job and builds the Docker image without pushing it, which is the safe way to test changes to the release
pipeline. Since packaging lives in `publish` (see below), a dispatch run leaves
the payload as a staged directory in the `dist-linux`/`dist-macos` artifacts
rather than as finished archives.

## CI jobs

* **fmt** — `cargo fmt --all --check`. On failure the diff goes to the log and
  each offending file gets a file-level annotation (rustfmt has no line-level
  machine-readable check output).
* **clippy** — `cargo clippy --locked --workspace --all-targets`. The lint set
  lives in `[lints.clippy]` in `Cargo.toml`. Deliberately no `-D warnings`: the
  `deny`-level lints there are clean and do fail the job, but the `warn`-level
  ones still fire, so they surface as annotations to burn down.
  Add `-- -D warnings` once they are gone. Diagnostics become inline
  annotations via [`problem-matchers/rust.json`](problem-matchers/rust.json), a
  plain regex config registered with `::add-matcher::` — no third-party action.
* **test** — `cargo-nextest nextest run --profile ci` plus `cargo test --doc`
  (nextest does not run doctests). The `ci` profile in `.config/nextest.toml`
  writes `target/nextest/ci/junit.xml`, which is turned into per-test
  annotations. nextest is invoked as `cargo-nextest nextest …`, **not**
  `cargo nextest …`, because `.cargo/config.toml` aliases the latter to
  cargo-run-bin, which would recompile nextest from source on every run.
  Without `--features external-tool-tests`, the two test targets that shell
  out to third-party tools are not built here.
* **external-tools** — the same runner (no Docker), running only
  `tests/bam_external_tools.rs` and `tests/qc_report.rs`, which cross-check
  rastair against samtools, bismark, modkit, modbedtools and the R QC report.
  Kept separate so third-party CLI drift or a flaky download does not redden
  the main test signal; it runs in parallel with `test`.
  * It reuses the `test` job's `shared-key: ci` cache with `save-if: false`,
    so the dependency tree comes back warm without a second cache entry.
  * `--test <name>` rather than a nextest filter expression, because it also
    stops cargo compiling the test binaries the `test` job already covers.
  * `.github/scripts/install-external-tools.sh` (runnable locally) fetches
    bismark, modkit and uv; neither bismark nor modkit is packaged for
    Debian/Ubuntu. ~19 MB, ~4 s — not worth caching. R and its `r-cran-*`
    packages come from apt (~59 s), which is what lets `qc_report.rs`
    render the report instead of self-skipping; drop them if that minute is
    not worth it.
  * The tool versions that matter are pinned in that script, with the reason
    beside each; the `tests/bam_external_tools.rs` module doc lists them.
  * `Dockerfile.ci` runs these tests on macOS, which has no modkit or Bismark
    build, but **CI does not build it** — this job installs
    onto the runner instead so it can share the cargo cache. That image has no
    R (so `qc_report` self-skips there) and takes its tools from bioconda,
    so it is a fallback rather than a mirror; this job is the source of truth.

## Conventions

**Toolchain.** [`rust-toolchain.toml`](../rust-toolchain.toml) is the single
source of truth for the Rust version. No workflow and no Dockerfile pins one:
they all install rustup with `--default-toolchain none` and let that file decide.
[`scripts/check-toolchain-pins.sh`](scripts/check-toolchain-pins.sh) enforces
this (run it locally; the `toolchain-pins` job runs it in CI) and also checks
that `Cargo.toml`'s `rust-version` matches. That is why there is a local
[`actions/setup-rust`](actions/setup-rust/action.yml) instead of
`dtolnay/rust-toolchain`: that action takes the version from its own `@rev` or a
`toolchain:` input, so the version would have to be duplicated in every workflow,
and it assumes rustup already exists on the runner — which is false inside the
`redhat/ubi8:8.8` release container. The composite action covers both cases.

**Packaging happens once, in `publish`.** The build jobs only *stage* a
directory (binary + `scripts/` + LICENSE + README) and upload that; `publish`
turns each staged directory into the `.tar.gz` (Linux) / `.zip` (macOS) that
`docs/src/installation.md` links to. Archiving in the build jobs instead would
make every Actions-tab download a GitHub zip wrapped around a tar.gz, since
`upload-artifact` always zips. Two consequences of routing the payload through
an artifact: `upload-artifact` does not preserve file modes, so `publish`
re-applies `chmod +x`; and the macOS zip is not the one submitted to
`notarytool`, which is fine because the ticket is bound to the signed binary and
served from Apple's CDN (nothing is stapled to the archive).

**Action pinning.** Every third-party action is pinned to a full commit SHA with
the human-readable tag in a trailing comment. Tags are mutable; SHAs are not, and
`softprops/action-gh-release` in particular runs with `contents: write`. When
bumping, resolve the new SHA with
`gh api repos/<owner>/<repo>/git/ref/tags/<tag>`.

## Not automated yet

**Build provenance attestation.** `actions/attest-build-provenance` would make
GitHub sign a statement — "this exact binary, identified by its SHA-256, was
produced by this workflow file at this commit, on a GitHub-hosted runner" — and
publish it to a public transparency log. Anyone could then run
`gh attestation verify rastair-v2.2.0-x86_64-unknown-linux-gnu.tar.gz --repo <owner>/rastair`
and get a yes/no answer on whether that download really came from this pipeline.
It needs `id-token: write` + `attestations: write` and about five lines in the
publish job. It is complementary to the Apple notarization, which only covers
the macOS binaries and only proves the Developer ID signed them, not which
pipeline built them.

## Release gate

`resolve-version` refuses (fails, so nothing is built or published) unless the
tag is `v` + a full semver version, the tagged commit is an ancestor of
`origin/main`, and the version matches `[package].version` in `Cargo.toml`. A
tag push carries no branch, so ancestry is the only way to tell a release from
`main` from a tag on a feature branch.

## Docker image

The `docker` job builds `Dockerfile` at the tag and pushes
`sbludwig/rastair:version-X.Y.Z`, the tag `README.md` and
`docs/src/installation.md` tell users to pull, plus `latest` for releases
without a `-` (so not for `v2.2.0-rc.1`). It runs after `checks`, in parallel
with the binary builds. Docker Hub's own Automated Builds must stay off for the
repository, or they push images independently of this workflow.

## Required configuration

None of this is needed for `ci.yml` — only for tagged releases.

Everything below lives in the **`release` environment**, not at repository level:
Settings → Environments → `release`. The three jobs that consume it
(`build-macos`, `publish`, `docs`) therefore declare `environment: release`;
without that line every `secrets.*`/`vars.*` reference silently resolves to the
empty string and the guards in those jobs fail with "Missing …".

The environment currently has no protection rules, so a `v*` tag deploys without
waiting for an approval. Adding required reviewers there is the place to change
that — it needs no workflow edit.

### Environment secrets

Settings → Environments → `release` → **Environment secrets**

| Name | Used by | Notes |
| --- | --- | --- |
| `MACOS_CERT_B64` | macOS build | Base64 of the "Developer ID Application" `.p12` (`base64 -i cert.p12 \| pbcopy`) |
| `CERT_PASSWORD` | macOS build | Password of that `.p12`; also used as the temporary keychain password |
| `APPLE_ID` | macOS build | Apple ID of the notarization account |
| `APPLE_TEAM_ID` | macOS build | 10-character Apple Developer Team ID |
| `APPLE_NOTARIZATION_PASSWORD` | macOS build | App-specific password, **not** the Apple ID password |
| `MACOS_SIGN_IDENTITY` | macOS build | e.g. `Developer ID Application: … (TEAMID)` |
| `AWS_ACCESS_KEY_ID` | release upload | Key with write access to the release bucket |
| `AWS_SECRET_ACCESS_KEY` | release upload | |
| `AWS_ACCESS_KEY_ID_DOC` | docs deploy | Key with write access to the docs bucket + CloudFront |
| `AWS_SECRET_KEY_DOC` | docs deploy | Note the name: `..._SECRET_KEY_DOC`, not `..._SECRET_ACCESS_KEY_DOC` |
| `CLOUDFRONT_DISTRIBUTION_ID` | docs deploy | Not actually sensitive, but it is stored as a secret, so the workflow reads it via `secrets.` |

The `docker` job reads two **repository** secrets instead (Settings → Secrets
and variables → Actions): `DOCKER_USERNAME` and `DOCKER_TOKEN`, a Docker Hub
access token with write access to `sbludwig/rastair`.

### Environment variables

Settings → Environments → `release` → **Environment variables**

| Name | Used by | Example |
| --- | --- | --- |
| `S3_BUCKET` | release upload | release artifact bucket |
| `AWS_REGION` | release upload | e.g. `eu-west-2` |
| `S3_BUCKET_DOC` | docs deploy | bucket serving the docs site |
| `AWS_REGION_DOC` | docs deploy | region of that bucket |
| `ALL_APPLE_CERTS` | macOS build | whitespace-separated URLs of extra Apple root/intermediate `.cer` files |

**CRLF trap for multi-line values.** The web UI stores anything typed into a
multi-line value box with `\r\n` endings, and shell word splitting breaks on
IFS (space/tab/newline) but *not* on `\r`. A naive `for x in $VAR` therefore
hands every element except the last a trailing carriage return — for
`ALL_APPLE_CERTS` that surfaced as `curl: (3) URL using bad/illegal format`.
The macOS job strips the CRs before splitting; do the same in any new step that
iterates over a multi-line variable. (`base64 --decode` is safe: it ignores CR.)

## Cutting a release

1. Bump the version everywhere listed under "Release version bump checklist" in
   [`AGENTS.md`](../AGENTS.md).
2. Push the commit, wait for CI to go green.
3. `git tag v2.2.1 && git push origin v2.2.1`.

The tag must match `[package].version` in `Cargo.toml` exactly (`v` + version) or
the workflow stops before building anything.
