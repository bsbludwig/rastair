//! Bounded collection of labelled candidates, and the train/holdout draw.
//!
//! Training reads every site at several depths, and the unit it samples is
//! the site: every row of a site, at every depth and for every alt, carries
//! one key, drawn from the seed, the model and the site, so a reservoir
//! keeps or drops a site whole, and the draw takes a site with all its
//! depths. The forests then learn how one site's evidence changes with depth
//! rather than one depth of each of more sites.
//!
//! Each model keeps a sample per [`Cell`] (class and [`Category`], see
//! `train::difficulty`): the sites with the smallest keys of the class, as
//! many as the draw can take with a full holdout, and the smallest of each
//! cell, a [`CATEGORY_FLOOR`] of that, so a rare category keeps enough sites
//! for its floor. Keys are uniform, so either way a cell keeps a uniform
//! sample of its sites, whatever order segments arrived in.
//!
//! The draw takes each class's request across the categories in proportion
//! to the rows collection saw of each, positives lifted to at least
//! [`CATEGORY_FLOOR`] of the request; the holdout keeps every cell's share of
//! the population, so an ML threshold means what it did, except that a cell
//! the draw exhausted leaves its share to the rest of its class.

use crate::metrics::ml::types::MlModel;
use color_eyre::eyre::{Context as _, ContextCompat as _, Result, ensure};
use ndarray::{Array1, Array2};
use seqair_types::SmolStr;
use std::{cmp::Ordering, collections::HashSet};
use tracing::warn;

/// Most rows held back from training for Platt calibration, and the
/// headroom per class a reservoir keeps beyond the training draw.
const MAX_HOLDOUT: usize = 100_000;

/// The least share of a class's positive sites the draw takes from any
/// category that has some, and the share of a class's reservoir each cell
/// keeps for it.
///
/// True SNVs in poorly mappable columns are under 3% of those a library
/// offers. Drawing 5% of the positives from there (on top of a uniform draw,
/// trained at 26x, scored on HG001 at 30x and 10x) cut 30x SNV errors by 5%
/// and left 10x unchanged; 10% and 15% cut 30x errors by 7% but raised 10x
/// errors by 2% and 5%, as the forests then called fewer SNVs elsewhere.
pub(super) const CATEGORY_FLOOR: f64 = 0.05;

/// Whether the truth set claims a candidate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Label {
    Positive,
    Negative,
}

impl Label {
    pub(super) const ALL: [Self; 2] = [Self::Positive, Self::Negative];

    pub(super) const fn of(in_truth: bool) -> Self {
        if in_truth { Self::Positive } else { Self::Negative }
    }

    const fn is_positive(self) -> bool {
        matches!(self, Self::Positive)
    }

    const fn index(self) -> usize {
        match self {
            Self::Positive => 0,
            Self::Negative => 1,
        }
    }

    /// The target value biosphere fits on.
    pub(super) const fn weight(self) -> f64 {
        match self {
            Self::Positive => 1.0,
            Self::Negative => 0.0,
        }
    }
}

/// A difficulty category, by its index in the run's categories.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Category(pub(super) u8);

/// A class and category: the unit a reservoir keeps and the draw takes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Cell {
    pub(super) label: Label,
    pub(super) category: Category,
}

impl Cell {
    /// Cells are stored category by category, positive first.
    pub(super) fn index(self) -> usize {
        usize::from(self.category.0) * 2 + self.label.index()
    }

    pub(super) fn at(index: usize) -> Self {
        let label = if index.is_multiple_of(2) { Label::Positive } else { Label::Negative };
        Self { label, category: Category(u8::try_from(index / 2).unwrap_or(u8::MAX)) }
    }
}

/// One value per [`Label`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(super) struct ByLabel<T> {
    pub(super) positive: T,
    pub(super) negative: T,
}

impl<T: Copy> ByLabel<T> {
    pub(super) const fn get(&self, label: Label) -> T {
        match label {
            Label::Positive => self.positive,
            Label::Negative => self.negative,
        }
    }
}

/// How many sites of each class a training draw asks for.
pub(super) type SamplingRequest = ByLabel<usize>;

impl SamplingRequest {
    /// The sites the draw asks of each cell, given the rows collection `seen`
    /// per cell: a class's request split in proportion to its categories'
    /// rows, positives lifted to at least [`CATEGORY_FLOOR`] of it in every
    /// category that has some.
    #[expect(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "counts far below 2^52, and a rounded share of a usize fits one"
    )]
    pub(super) fn by_cell(self, seen: &[u64]) -> Vec<usize> {
        let mut wanted = vec![0; seen.len()];
        for label in Label::ALL {
            let cells: Vec<usize> =
                (0..seen.len()).filter(|&i| Cell::at(i).label == label).collect();
            let total: u64 = cells.iter().filter_map(|&i| seen.get(i)).sum();
            if total == 0 {
                continue;
            }
            let weight = |share: f64| match label {
                Label::Positive if share > 0.0 => share.max(CATEGORY_FLOOR),
                _ => share,
            };
            let weights: Vec<f64> = cells
                .iter()
                .map(|&i| weight(seen.get(i).copied().unwrap_or(0) as f64 / total as f64))
                .collect();
            let sum: f64 = weights.iter().sum();
            for (&i, w) in cells.iter().zip(weights) {
                if let Some(n) = wanted.get_mut(i) {
                    *n = (self.get(label) as f64 * w / sum).round() as usize;
                }
            }
        }
        wanted
    }

    /// What the draw takes from each cell of `available` sites: its share
    /// of the request, but never more than [`training_share`] of it, so a
    /// holdout always remains.
    pub(super) fn draw_from(self, seen: &[u64], available: &[usize]) -> Vec<usize> {
        self.by_cell(seen)
            .into_iter()
            .zip(available)
            .map(|(n, &available)| n.min(training_share(available)))
            .collect()
    }
}

/// The per-cell counts of one class.
pub(super) fn class_total(cells: &[usize], label: Label) -> usize {
    cells.iter().enumerate().filter(|(i, _)| Cell::at(*i).label == label).map(|(_, n)| n).sum()
}

/// How many of `available` sites the training draw may take.
fn training_share(available: usize) -> usize {
    if available <= 1 {
        return available;
    }
    (available / 5 * 4).max(1)
}

/// The key of a site for one model: the same for every row of the site, and
/// independent between models, so one model's sample does not follow what
/// another was offered.
#[derive(Debug, Clone, Copy)]
pub(super) struct SiteKeys {
    seed: u64,
    model: u64,
}

impl SiteKeys {
    pub(super) fn new(seed: u64, model: MlModel) -> Self {
        Self { seed, model: u64::try_from(model.index()).unwrap_or(u64::MAX) }
    }

    fn key(self, chrom: &str, pos: u64) -> u64 {
        let words = [self.seed, self.model, pos].map(u64::to_le_bytes);
        crate::utils::stable_hash(words.iter().flatten().chain(chrom.as_bytes()))
    }
}

/// A site's rank among its model's: the smallest are the ones kept.
type SiteRank = (u64, SmolStr, u64);

/// One collected candidate; its features are the row at `offset` in
/// [`TrainingData::features`].
#[derive(Debug, Clone)]
pub(super) struct Example {
    pub(super) label: Label,
    category: Category,
    pub(super) chrom: SmolStr,
    pub(super) pos: u64,
    /// Which of its site's rows this is (a depth and an alt), so the rows of
    /// one site have an order of their own.
    row: u32,
    key: u64,
    offset: usize,
}

impl Example {
    pub(super) const fn cell(&self) -> Cell {
        Cell { label: self.label, category: self.category }
    }

    fn site_rank(&self) -> SiteRank {
        (self.key, self.chrom.clone(), self.pos)
    }

    fn by_site(&self, other: &Self) -> Ordering {
        self.key
            .cmp(&other.key)
            .then_with(|| self.chrom.cmp(&other.chrom))
            .then_with(|| self.pos.cmp(&other.pos))
    }

    /// Sites by key, a site's rows by their own order: a total order.
    fn by_key(&self, other: &Self) -> Ordering {
        self.by_site(other).then_with(|| self.row.cmp(&other.row))
    }

    fn same_site(&self, other: &Self) -> bool {
        self.pos == other.pos && self.chrom == other.chrom
    }
}

/// The rows a reservoir keeps, per class and per cell: a row is kept if its
/// site ranks among either.
#[derive(Debug, Clone, Copy)]
struct Caps {
    class: ByLabel<usize>,
    cell: ByLabel<usize>,
}

impl Caps {
    fn total(&self, cells: usize) -> usize {
        let per_category = self.cell.positive.saturating_add(self.cell.negative);
        (self.class.positive.saturating_add(self.class.negative))
            .saturating_add(per_category.saturating_mul(cells / 2))
    }
}

/// One model's candidates: a sample per [`Cell`] of everything offered,
/// with their feature rows in one flat buffer.
pub(super) struct TrainingData {
    /// Row-major, `stride` values per example.
    features: Vec<f32>,
    stride: usize,
    examples: Vec<Example>,
    caps: Caps,
    /// Every row ever offered per [`Cell`], including what trimming
    /// discarded; the draw's shares and the holdout follow these.
    seen: Vec<u64>,
    /// Candidates offered without a usable feature row.
    rejected: u64,
}

impl TrainingData {
    /// A reservoir for rows of `stride` features over `categories`, with
    /// room for `request` sites of up to `rows_per_site` rows each, a fifth
    /// more for the holdout's share of them, and a full holdout.
    #[expect(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "a share below one of a count, rounded up, fits a usize"
    )]
    pub(super) fn for_request(
        stride: usize,
        request: SamplingRequest,
        categories: usize,
        rows_per_site: usize,
    ) -> Self {
        let class =
            |sites: usize| sites.saturating_mul(rows_per_site).saturating_mul(5) / 4 + MAX_HOLDOUT;
        let class =
            ByLabel { positive: class(request.positive), negative: class(request.negative) };
        let floor = |n: usize| (n as f64 * CATEGORY_FLOOR).ceil() as usize;
        let cell = ByLabel { positive: floor(class.positive), negative: floor(class.negative) };
        Self::bounded(stride, categories, Caps { class, cell })
    }

    fn bounded(stride: usize, categories: usize, caps: Caps) -> Self {
        Self {
            features: Vec::new(),
            stride,
            examples: Vec::new(),
            caps,
            seen: vec![0; categories.saturating_mul(2)],
            rejected: 0,
        }
    }

    #[expect(clippy::too_many_arguments, reason = "the fields of one example")]
    pub(super) fn add_example(
        &mut self,
        row: &[f32],
        label: Label,
        category: Category,
        chrom: SmolStr,
        pos: u64,
        row_of_site: u32,
        keys: SiteKeys,
    ) -> Result<()> {
        ensure!(
            row.len() == self.stride,
            "Feature row has {} values, this model takes {}",
            row.len(),
            self.stride
        );
        let cell = Cell { label, category };
        let categories = self.seen.len() / 2;
        let seen = self.seen.get_mut(cell.index()).with_context(|| {
            format!("Category {} is not one of the run's {categories}", category.0)
        })?;
        *seen += 1;
        let offset = self.features.len();
        self.features.extend_from_slice(row);
        let key = keys.key(&chrom, pos);
        self.examples.push(Example { label, category, chrom, pos, row: row_of_site, key, offset });
        self.trim_if_oversized();
        Ok(())
    }

    pub(super) fn merge(&mut self, other: TrainingData) -> Result<()> {
        ensure!(
            self.stride == other.stride,
            "Cannot merge rows of {} values into rows of {}",
            other.stride,
            self.stride
        );
        ensure!(
            self.seen.len() == other.seen.len(),
            "Cannot merge {} categories into {}",
            other.seen.len() / 2,
            self.seen.len() / 2
        );
        let base = self.features.len();
        self.features.extend(other.features);
        self.examples.extend(other.examples.into_iter().map(|mut example| {
            example.offset = example.offset.saturating_add(base);
            example
        }));
        for (seen, other) in self.seen.iter_mut().zip(other.seen) {
            *seen += other;
        }
        self.rejected += other.rejected;
        self.trim_if_oversized();
        Ok(())
    }

    /// Trim only once the reservoir holds twice its caps, so trimming costs
    /// amortised O(1) per example.
    fn trim_if_oversized(&mut self) {
        if self.examples.len() >= self.caps.total(self.seen.len()).saturating_mul(2) {
            self.trim();
        }
    }

    /// Keep the rows whose site ranks among its class's smallest
    /// `caps.class` rows or its cell's smallest `caps.cell`; the site at a
    /// cut keeps all its rows.
    fn trim(&mut self) {
        let rank_of = |examples: &mut Vec<&Example>, cap: usize| -> Option<SiteRank> {
            let last = cap.checked_sub(1)?;
            if examples.len() <= cap {
                return None;
            }
            let (_, nth, _) = examples.select_nth_unstable_by(last, |a, b| a.by_site(b));
            Some(nth.site_rank())
        };
        let cells = self.seen.len();
        let mut per_class: [Vec<&Example>; 2] = Default::default();
        let mut per_cell: Vec<Vec<&Example>> = vec![Vec::new(); cells];
        for example in &self.examples {
            if let Some(class) = per_class.get_mut(example.label.index()) {
                class.push(example);
            }
            if let Some(cell) = per_cell.get_mut(example.cell().index()) {
                cell.push(example);
            }
        }
        // `None` is no cut: the class or cell keeps everything.
        let class_cut: Vec<Option<SiteRank>> = Label::ALL
            .iter()
            .zip(&mut per_class)
            .map(|(&label, examples)| rank_of(examples, self.caps.class.get(label)))
            .collect();
        let cell_cut: Vec<Option<SiteRank>> = per_cell
            .iter_mut()
            .enumerate()
            .map(|(i, examples)| rank_of(examples, self.caps.cell.get(Cell::at(i).label)))
            .collect();
        if class_cut.iter().chain(&cell_cut).all(Option::is_none) {
            return;
        }
        let within = |cut: Option<&Option<SiteRank>>, rank: &SiteRank| {
            cut.is_some_and(|cut| cut.as_ref().is_none_or(|cut| rank <= cut))
        };
        let examples = std::mem::take(&mut self.examples);
        let keep = examples
            .into_iter()
            .filter(|example| {
                let rank = example.site_rank();
                within(class_cut.get(example.label.index()), &rank)
                    || within(cell_cut.get(example.cell().index()), &rank)
            })
            .collect();
        self.rebuild(keep);
    }

    /// Trim to the caps and sort the survivors by key, which leaves each
    /// site's rows together.
    ///
    /// The kept set does not depend on merge order but its order does.
    pub(super) fn finish(&mut self) {
        self.trim();
        let mut examples = std::mem::take(&mut self.examples);
        examples.sort_unstable_by(Example::by_key);
        self.rebuild(examples);
    }

    /// Rewrite the feature buffer to hold exactly these examples' rows, in
    /// their order.
    fn rebuild(&mut self, examples: Vec<Example>) {
        let old = std::mem::take(&mut self.features);
        let stride = self.stride;
        let mut features = Vec::with_capacity(examples.len().saturating_mul(stride));
        let mut kept = Vec::with_capacity(examples.len());
        for mut example in examples {
            let row =
                example.offset.checked_add(stride).and_then(|end| old.get(example.offset..end));
            let Some(row) = row else {
                warn!(offset = example.offset, stride, "training example has no feature row");
                continue;
            };
            example.offset = features.len();
            features.extend_from_slice(row);
            kept.push(example);
        }
        self.features = features;
        self.examples = kept;
    }

    pub(super) fn row_of(&self, example: &Example) -> Option<&[f32]> {
        self.features.get(example.offset..example.offset.checked_add(self.stride)?)
    }

    pub(super) fn examples(&self) -> &[Example] {
        &self.examples
    }

    /// Rows offered per [`Cell`], in [`Cell::index`] order.
    pub(super) fn seen_by_cell(&self) -> &[u64] {
        &self.seen
    }

    pub(super) fn seen(&self) -> ByLabel<u64> {
        let class = |label| -> u64 {
            self.seen
                .iter()
                .enumerate()
                .filter(|(i, _)| Cell::at(*i).label == label)
                .map(|(_, n)| n)
                .sum()
        };
        ByLabel { positive: class(Label::Positive), negative: class(Label::Negative) }
    }

    /// Retained rows per [`Cell`], in [`Cell::index`] order.
    #[cfg(test)]
    fn kept_by_cell(&self) -> Vec<usize> {
        let mut kept = vec![0; self.seen.len()];
        for example in &self.examples {
            if let Some(n) = kept.get_mut(example.cell().index()) {
                *n += 1;
            }
        }
        kept
    }

    /// Retained sites per [`Cell`]: a finished reservoir holds a site's rows
    /// together.
    pub(super) fn sites_by_cell(&self) -> Vec<usize> {
        self.cells().iter().map(|cell| sites_of(&self.examples, cell).len()).collect()
    }

    /// The examples' indices per [`Cell`], in stored order.
    fn cells(&self) -> Vec<Vec<usize>> {
        let mut cells = vec![Vec::new(); self.seen.len()];
        for (index, example) in self.examples.iter().enumerate() {
            if let Some(cell) = cells.get_mut(example.cell().index()) {
                cell.push(index);
            }
        }
        cells
    }

    pub(super) fn reject(&mut self) {
        self.rejected += 1;
    }

    pub(super) fn rejected(&self) -> u64 {
        self.rejected
    }

    pub(super) fn len(&self) -> usize {
        self.examples.len()
    }

    pub(super) fn is_empty(&self) -> bool {
        self.examples.is_empty()
    }

    pub(super) fn positives(&self) -> usize {
        self.examples.iter().filter(|e| e.label.is_positive()).count()
    }

    /// Retained rows per class.
    pub(super) fn kept(&self) -> ByLabel<usize> {
        let positive = self.positives();
        ByLabel { positive, negative: self.len().saturating_sub(positive) }
    }
}

/// `cell`'s indices cut into runs of one site each.
fn sites_of<'a>(examples: &[Example], cell: &'a [usize]) -> Vec<&'a [usize]> {
    let same = |a: &usize, b: &usize| match (examples.get(*a), examples.get(*b)) {
        (Some(a), Some(b)) => a.same_site(b),
        _ => false,
    };
    cell.chunk_by(same).collect()
}

/// Feature rows widened to `f64`, with their labels' weights.
pub(super) struct Matrix {
    pub(super) features: Array2<f64>,
    pub(super) labels: Array1<f64>,
}

/// The rows a forest is fit on, and the held-out rows its Platt scaling is.
pub(super) struct Split {
    pub(super) train: Matrix,
    pub(super) holdout: Matrix,
    /// Distinct sites in the holdout per class; a site's depths are rows of
    /// one site.
    pub(super) holdout_sites: ByLabel<usize>,
}

/// Draw `request` sites for training (see [`SamplingRequest::by_cell`]), every
/// row of each, and a holdout from what is left. `data` must be finished.
///
/// The holdout keeps the proportion of rows collection saw of every
/// [`Cell`] ([`holdout_shape`]): the reservoir is far more balanced than the
/// population, and calibrating on it would shift what an ML threshold means.
/// It leaves out every site the draw took, so that a site the forest was
/// fitted on at one depth does not calibrate it at another, where it would
/// look surer than it is.
pub(super) fn split(data: &TrainingData, request: SamplingRequest) -> Result<Split> {
    let cells = data.cells();
    let sites: Vec<Vec<&[usize]>> =
        cells.iter().map(|cell| sites_of(&data.examples, cell)).collect();
    let drawn = request.draw_from(&data.seen, &sites.iter().map(Vec::len).collect::<Vec<_>>());
    ensure!(
        class_total(&drawn, Label::Positive) > 0,
        "No positive examples available for training"
    );
    ensure!(
        class_total(&drawn, Label::Negative) > 0,
        "No negative examples available for training"
    );

    let mut train = Vec::new();
    let mut rests: Vec<Vec<usize>> = Vec::with_capacity(sites.len());
    for (sites, &n) in sites.iter().zip(&drawn) {
        let (taken, left) = sites.split_at(n.min(sites.len()));
        train.extend(taken.iter().flat_map(|site| site.iter().copied()));
        rests.push(left.iter().flat_map(|site| site.iter().copied()).collect());
    }
    let site = |index: &usize| data.examples.get(*index).map(|e| (e.chrom.clone(), e.pos));
    let trained: HashSet<(SmolStr, u64)> = train.iter().filter_map(site).collect();
    let leftover: Vec<Vec<usize>> = rests
        .into_iter()
        .map(|rest| {
            rest.into_iter()
                .filter(|index| site(index).is_none_or(|s| !trained.contains(&s)))
                .collect()
        })
        .collect();
    let holdout = holdout_shape(&data.seen, &leftover.iter().map(Vec::len).collect::<Vec<_>>());
    let holdout_indices: Vec<usize> =
        leftover.iter().zip(holdout).flat_map(|(left, n)| left.iter().take(n).copied()).collect();
    let held_sites = |label| {
        holdout_indices
            .iter()
            .filter_map(|&i| data.examples.get(i))
            .filter(|e| e.label == label)
            .map(|e| (&e.chrom, e.pos))
            .collect::<HashSet<_>>()
            .len()
    };
    let holdout_sites =
        ByLabel { positive: held_sites(Label::Positive), negative: held_sites(Label::Negative) };
    Ok(Split {
        train: build_matrix(data, train)?,
        holdout: build_matrix(data, holdout_indices)?,
        holdout_sites,
    })
}

/// The largest holdout, at most [`MAX_HOLDOUT`] rows, that keeps the
/// population's class ratio and, within each class, the population's shares
/// of the cells that have leftovers, and fits those leftovers. A cell the
/// training draw exhausted gives its share to the other cells of its class:
/// held to it, a single rare site would shrink the whole holdout. A class
/// with leftovers keeps at least one row: Platt calibration cannot be fit
/// without both.
///
/// Falls back to [`capped_leftovers`] when there is no population to follow.
fn holdout_shape(seen: &[u64], leftover: &[usize]) -> Vec<usize> {
    let total: u64 = seen.iter().sum();
    if total == 0 {
        let class = capped_leftovers(
            class_total(leftover, Label::Positive),
            class_total(leftover, Label::Negative),
        );
        let mut room = [class.positive, class.negative];
        return leftover
            .iter()
            .enumerate()
            .map(|(i, &left)| {
                let room = room.get_mut(Cell::at(i).label.index());
                room.map_or(0, |room| {
                    let n = left.min(*room);
                    *room -= n;
                    n
                })
            })
            .collect();
    }
    let total = u128::from(total);
    let class = |label| {
        seen.iter()
            .zip(leftover)
            .enumerate()
            .filter(move |(i, _)| Cell::at(*i).label == label)
            .map(|(i, (&n, &left))| (i, u128::from(n), left))
    };
    let live = |label| class(label).filter(|&(_, n, left)| n > 0 && left > 0);
    let population = |label| class(label).map(|(_, n, _)| n).sum::<u128>();
    let live_population = |label| live(label).map(|(_, n, _)| n).sum::<u128>();
    // The most rows a class can hold with each live cell at its share.
    let room = |label| {
        let shared = live_population(label);
        live(label).map(|(_, n, left)| (left as u128).saturating_mul(shared) / n).min()
    };
    let max = MAX_HOLDOUT as u128;
    let mut size = max.min(leftover.iter().sum::<usize>() as u128);
    for label in Label::ALL {
        if let Some(room) = room(label) {
            size = size.min(room.min(max) * total / population(label));
        }
    }
    let at_least = |label| u128::from(room(label).is_some());
    let positive = ((size * population(Label::Positive) + total / 2) / total)
        .min(size.saturating_sub(at_least(Label::Negative)))
        .max(at_least(Label::Positive));
    let negative = size.saturating_sub(positive).max(at_least(Label::Negative));

    let mut holdout = vec![0; leftover.len()];
    for (label, target) in [(Label::Positive, positive), (Label::Negative, negative)] {
        let shared = live_population(label);
        if shared == 0 {
            continue;
        }
        // Rounded at cumulative shares, so the cells sum to the target.
        let (mut cumulative, mut assigned) = (0, 0);
        for (i, n, left) in live(label) {
            cumulative += n;
            let end = (target * cumulative + shared / 2) / shared;
            if let Some(slot) = holdout.get_mut(i) {
                *slot = usize::try_from(end - assigned).unwrap_or(left).min(left);
            }
            assigned = end;
        }
    }
    holdout
}

/// Every leftover, together bounded by [`MAX_HOLDOUT`] and split in the
/// leftovers' own proportion.
fn capped_leftovers(leftover_pos: usize, leftover_neg: usize) -> ByLabel<usize> {
    let total = leftover_pos.saturating_add(leftover_neg);
    if total <= MAX_HOLDOUT {
        return ByLabel { positive: leftover_pos, negative: leftover_neg };
    }
    let share = MAX_HOLDOUT as u128 * leftover_pos as u128 / total as u128;
    let want_pos = usize::try_from(share).unwrap_or(MAX_HOLDOUT);
    ByLabel {
        positive: want_pos.min(leftover_pos),
        negative: MAX_HOLDOUT.saturating_sub(want_pos).min(leftover_neg),
    }
}

/// The selected examples' rows, in stored (key) order, widened to `f64`.
fn build_matrix(data: &TrainingData, mut indices: Vec<usize>) -> Result<Matrix> {
    ensure!(
        !indices.is_empty(),
        "No examples left for this matrix: training needs a holdout for Platt calibration. \
         Provide more training data."
    );
    ensure!(data.stride > 0, "Training data carries no features");
    indices.sort_unstable();

    let mut values = Vec::with_capacity(indices.len().saturating_mul(data.stride));
    let mut labels = Vec::with_capacity(indices.len());
    for &index in &indices {
        let example =
            data.examples.get(index).with_context(|| format!("No training example {index}"))?;
        let row = data
            .row_of(example)
            .with_context(|| format!("Training example {index} has no feature row"))?;
        values.extend(row.iter().copied().map(f64::from));
        labels.push(example.label.weight());
    }

    Ok(Matrix {
        features: Array2::from_shape_vec((indices.len(), data.stride), values)
            .wrap_err("Failed to build feature matrix")?,
        labels: Array1::from_vec(labels),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use hegel::generators as gs;

    const POS: Label = Label::Positive;
    const NEG: Label = Label::Negative;
    const EASY: Category = Category(0);
    const HARD: Category = Category(1);
    const KEYS: fn() -> SiteKeys = || SiteKeys::new(0, MlModel::Cpg);

    fn unbounded() -> Caps {
        Caps {
            class: ByLabel { positive: usize::MAX / 8, negative: usize::MAX / 8 },
            cell: ByLabel { positive: usize::MAX / 8, negative: usize::MAX / 8 },
        }
    }

    fn caps(positive: usize, negative: usize, cell: usize) -> Caps {
        Caps {
            class: ByLabel { positive, negative },
            cell: ByLabel { positive: cell, negative: cell },
        }
    }

    fn classes(positive: usize, negative: usize) -> ByLabel<usize> {
        ByLabel { positive, negative }
    }

    /// Row `i` is `[i, i + 0.5, i + 0.25]`, the only row of site `i`.
    fn data_of(labels: &[Label]) -> TrainingData {
        data_with(labels.iter().map(|&label| (label, EASY)))
    }

    /// [`data_of`] with each example's category, over two categories.
    fn data_with(examples: impl IntoIterator<Item = (Label, Category)>) -> TrainingData {
        let mut data = TrainingData::bounded(3, 2, unbounded());
        for (i, (label, category)) in (0_u32..).zip(examples) {
            #[expect(clippy::cast_precision_loss, reason = "test positions are small")]
            let base = i as f32;
            data.add_example(
                &[base, base + 0.5, base + 0.25],
                label,
                category,
                "chr1".into(),
                i.into(),
                0,
                KEYS(),
            )
            .unwrap();
        }
        data
    }

    fn row(data: &TrainingData, index: usize) -> Option<&[f32]> {
        data.row_of(data.examples.get(index)?)
    }

    #[test]
    fn rows_keep_their_boundaries() {
        let data = data_of(&[POS, NEG, NEG]);
        assert_eq!(data.kept(), classes(1, 2));
        assert_eq!(row(&data, 0), Some(&[0.0, 0.5, 0.25][..]));
        assert_eq!(row(&data, 2), Some(&[2.0, 2.5, 2.25][..]));
        assert_eq!(row(&data, 3), None);
    }

    /// A reservoir capped below the draw would discard the very sites the
    /// draw asks for, and one without holdout headroom would starve Platt.
    #[test]
    fn a_reservoir_has_room_for_its_draw_at_every_depth_and_a_full_holdout() {
        let data = TrainingData::for_request(3, classes(8_000, 20_000), 5, 4);
        assert_eq!(data.caps.class, classes(40_000 + MAX_HOLDOUT, 100_000 + MAX_HOLDOUT));
        assert_eq!(data.caps.cell, classes(7_000, 10_000));
        assert_eq!(data.seen.len(), 10);
    }

    #[test]
    fn a_row_of_the_wrong_width_or_category_is_rejected() {
        let mut data = TrainingData::bounded(3, 2, unbounded());
        let mut add = |row: &[f32], category| {
            data.add_example(row, POS, category, "chr1".into(), 0, 0, KEYS())
        };
        assert!(add(&[1.0, 2.0], EASY).is_err());
        assert!(add(&[1.0, 2.0, 3.0], Category(2)).is_err());
        assert!(data.is_empty());
    }

    #[test]
    fn rows_of_another_width_or_categories_are_not_merged() {
        let mut data = TrainingData::bounded(2, 2, unbounded());
        assert!(data.merge(data_of(&[POS])).is_err());
        let mut data = TrainingData::bounded(3, 3, unbounded());
        assert!(data.merge(data_of(&[POS])).is_err());
        assert!(data.is_empty());
    }

    #[test]
    fn merging_appends_rows_without_shifting_them() {
        let mut left = data_of(&[POS, NEG]);
        left.merge(data_of(&[NEG])).unwrap();
        assert_eq!(left.len(), 3);
        assert_eq!(row(&left, 2), Some(&[0.0, 0.5, 0.25][..]));
    }

    #[test]
    fn a_matrix_widens_only_the_selected_rows_in_stored_order() {
        let data = data_of(&[POS, NEG, NEG, POS]);
        let matrix = build_matrix(&data, vec![3, 0]).unwrap();
        assert_eq!(matrix.features.shape(), &[2, 3]);
        assert_eq!(matrix.features.row(0).to_vec(), vec![0.0_f64, 0.5, 0.25]);
        assert_eq!(matrix.features.row(1).to_vec(), vec![3.0_f64, 3.5, 3.25]);
        assert_eq!(matrix.labels.to_vec(), vec![1.0, 1.0]);
    }

    #[test]
    fn an_empty_selection_is_an_error() {
        assert!(build_matrix(&data_of(&[POS]), Vec::new()).is_err());
    }

    /// Cells in [`Cell::index`] order over two categories.
    fn cells(easy_pos: u64, easy_neg: u64, hard_pos: u64, hard_neg: u64) -> [u64; 4] {
        [easy_pos, easy_neg, hard_pos, hard_neg]
    }

    #[test]
    fn negatives_follow_their_categories_and_rare_positives_get_the_floor() {
        let request = classes(1_000, 10_000);
        // 1% of positives and 10% of negatives are hard.
        let wanted = request.by_cell(&cells(9_900, 90_000, 100, 10_000));
        let [easy_pos, easy_neg, hard_pos, hard_neg] = wanted.as_slice() else { panic!() };
        assert_eq!((*easy_neg, *hard_neg), (9_000, 1_000));
        assert_eq!(easy_pos + hard_pos, 1_000);
        // 0.05 / (0.99 + 0.05) of the request.
        assert_eq!(*hard_pos, 48);
        // Above the floor, positives follow their share too.
        let wanted = request.by_cell(&cells(800, 800, 200, 200));
        assert_eq!(wanted, vec![800, 8_000, 200, 2_000]);
    }

    #[test]
    fn a_category_with_nothing_seen_gets_nothing_drawn() {
        let wanted = classes(1_000, 1_000).by_cell(&cells(500, 500, 0, 0));
        assert_eq!(wanted, vec![1_000, 1_000, 0, 0]);
    }

    #[test]
    fn a_draw_is_capped_by_both_the_request_and_the_pool() {
        let seen = cells(900, 900, 100, 100);
        let request = classes(9_000, 18_000);
        assert_eq!(request.draw_from(&seen, &[100_000; 4]), request.by_cell(&seen));
        assert_eq!(request.draw_from(&seen, &[10, 5_000, 10, 0]), vec![8, 4_000, 8, 0]);
    }

    #[test]
    fn the_training_draw_never_takes_a_whole_class() {
        assert_eq!(training_share(0), 0);
        assert_eq!(training_share(1), 1);
        assert_eq!(training_share(10), 8);
        assert!(training_share(1_000_000) > 20_000);
    }

    /// Example `i` of `n` is a site of its own, positive when even, hard when
    /// divisible by four.
    fn offered(data: &mut TrainingData, keys: SiteKeys, positions: impl Iterator<Item = u16>) {
        for i in positions {
            let category = if i % 4 == 0 { HARD } else { EASY };
            let row = [f32::from(i), 0.0, 0.0];
            data.add_example(
                &row,
                Label::of(i % 2 == 0),
                category,
                "chr1".into(),
                i.into(),
                0,
                keys,
            )
            .unwrap();
        }
    }

    #[test]
    fn a_reservoir_keeps_a_class_cap_plus_each_cells_floor_and_counts_everything() {
        let mut data = TrainingData::bounded(3, 2, caps(30, 40, 5));
        offered(&mut data, KEYS(), 0..800);
        data.trim();
        let kept = data.kept_by_cell();
        let [easy_pos, easy_neg, hard_pos, hard_neg] = kept.as_slice() else { panic!() };
        assert!(easy_pos + hard_pos <= 30 + 5 + 5, "{kept:?}");
        assert!(easy_neg + hard_neg <= 40 + 5 + 5, "{kept:?}");
        // Every cell with sites keeps at least its floor.
        assert!(
            kept.iter().zip(data.seen_by_cell()).all(|(&n, &seen)| seen == 0 || n >= 5),
            "{kept:?}"
        );
        for example in data.examples() {
            assert_eq!(data.row_of(example).map(<[f32]>::len), Some(3));
        }
        assert_eq!(data.seen(), ByLabel { positive: 400, negative: 400 });
        assert_eq!(data.seen_by_cell(), &[200, 400, 200, 0]);
    }

    /// The floor is what a rare cell keeps when the class cap would leave it
    /// almost nothing.
    #[test]
    fn a_rare_cell_keeps_its_floor() {
        let mut data = TrainingData::bounded(3, 2, caps(10, 10, 6));
        for i in 0..1_000_u16 {
            let category = if i % 100 == 0 { HARD } else { EASY };
            let row = [f32::from(i), 0.0, 0.0];
            data.add_example(&row, POS, category, "chr1".into(), i.into(), 0, KEYS()).unwrap();
        }
        data.trim();
        let [_, _, hard, _] = data.kept_by_cell().try_into().unwrap();
        assert_eq!(hard, 6);
    }

    /// A row must stay with its own example through trimming: each row here
    /// states its position and class, so a row paired with a neighbour's
    /// label shows up as a mismatch.
    #[test]
    fn trimming_keeps_every_row_with_its_own_example() {
        let marker = |label: Label| if label.is_positive() { 1.0_f32 } else { -1.0 };
        let mut data = TrainingData::bounded(3, 2, caps(7, 9, 1));
        for pos in 0..500_u16 {
            let label = Label::of(pos % 3 == 0);
            let row = [f32::from(pos), marker(label), 0.0];
            data.add_example(&row, label, EASY, "chr1".into(), pos.into(), 0, KEYS()).unwrap();
        }
        data.trim();

        for example in data.examples() {
            let row = data.row_of(example).unwrap();
            assert_eq!(row.first().copied().map(f64::from), Some(example.pos as f64));
            assert_eq!(row.get(1).copied(), Some(marker(example.label)));
        }
    }

    /// A site is kept or dropped whole, at every depth it was read at.
    #[hegel::test]
    fn a_reservoir_keeps_every_row_of_a_site_or_none(tc: hegel::TestCase) {
        let sites = tc.draw(gs::integers::<u16>().min_value(1).max_value(300));
        let cap = tc.draw(gs::integers::<usize>().min_value(1).max_value(50));
        let mut data = TrainingData::bounded(3, 2, caps(cap, cap, 1));
        let mut rows_of_site = Vec::new();
        for site in 0..sites {
            let rows = tc.draw(gs::integers::<u32>().min_value(1).max_value(4));
            rows_of_site.push(rows);
            for depth in 0..rows {
                #[expect(clippy::cast_precision_loss, reason = "small numbers")]
                let row = [f32::from(site), depth as f32, 0.0];
                data.add_example(&row, POS, EASY, "chr1".into(), site.into(), depth, KEYS())
                    .unwrap();
            }
        }
        data.finish();
        let mut kept = std::collections::HashMap::<u64, u32>::new();
        for example in data.examples() {
            *kept.entry(example.pos).or_default() += 1;
        }
        for (pos, n) in kept {
            let all = rows_of_site.get(usize::try_from(pos).unwrap()).copied();
            assert_eq!(Some(n), all, "site {pos}");
        }
    }

    #[test]
    fn merged_reservoirs_stay_bounded() {
        let mut left = TrainingData::bounded(3, 2, caps(2, 2, 1));
        let mut right = TrainingData::bounded(3, 2, caps(2, 2, 1));
        offered(&mut left, KEYS(), 0..50);
        offered(&mut right, KEYS(), 50..100);
        left.merge(right).unwrap();
        left.trim();
        assert!(left.kept().positive <= 4 && left.kept().negative <= 4, "{:?}", left.kept());
        assert_eq!(left.seen(), ByLabel { positive: 50, negative: 50 });
    }

    /// `--seed` only reproduces a run if the keys are seeded and the merged
    /// order does not depend on which segment finished first.
    #[test]
    fn the_same_seed_collects_the_same_examples_in_the_same_order() {
        fn segment_of(seed: u64, segment: u16, caps: Caps) -> TrainingData {
            let mut data = TrainingData::bounded(3, 2, caps);
            offered(
                &mut data,
                SiteKeys::new(seed, MlModel::Cpg),
                segment * 100..segment * 100 + 40,
            );
            data
        }

        fn collect(seed: u64, merge_order: [u16; 4], caps: Caps) -> Vec<(u64, u64)> {
            let mut merged = TrainingData::bounded(3, 2, caps);
            for segment in merge_order {
                merged.merge(segment_of(seed, segment, caps)).unwrap();
            }
            merged.finish();
            merged.examples().iter().map(|e| (e.pos, e.key)).collect()
        }

        // Below the caps, where merging is concatenation, and tight enough
        // that the reservoir does the choosing.
        for caps in [caps(1_000, 1_000, 10), caps(5, 5, 1)] {
            let in_order = collect(7, [0, 1, 2, 3], caps);
            assert!(!in_order.is_empty());
            assert_eq!(
                in_order,
                collect(7, [3, 1, 0, 2], caps),
                "merge order mattered at {caps:?}"
            );
            assert_ne!(in_order, collect(8, [0, 1, 2, 3], caps), "seed ignored at {caps:?}");
        }
    }

    #[test]
    fn every_site_and_model_has_its_own_key_and_every_row_of_a_site_shares_it() {
        let key = |model, chrom, pos| SiteKeys::new(7, model).key(chrom, pos);
        let first = key(MlModel::Cpg, "chr1", 5);
        assert_eq!(first, key(MlModel::Cpg, "chr1", 5));
        assert_ne!(first, key(MlModel::Cpg, "chr1", 6));
        assert_ne!(first, key(MlModel::Cpg, "chr2", 5));
        assert_ne!(first, key(MlModel::Others, "chr1", 5));
    }

    #[hegel::test]
    fn no_site_is_both_trained_on_and_held_out(tc: hegel::TestCase) {
        let sites = tc.draw(gs::integers::<u32>().min_value(10).max_value(60));
        let mut data = TrainingData::bounded(3, 2, unbounded());
        for site in 0..sites {
            let label = Label::of(site % 2 == 0);
            for depth in 0..tc.draw(gs::integers::<u32>().min_value(1).max_value(3)) {
                // A site's first depth is easy, so both classes have
                // something to draw; a derived category can differ by depth.
                let category = if depth == 0 || tc.draw(gs::booleans()) { EASY } else { HARD };
                #[expect(clippy::cast_precision_loss, reason = "test positions are small")]
                let row = [site as f32, depth as f32, 0.0];
                data.add_example(&row, label, category, "chr1".into(), site.into(), depth, KEYS())
                    .unwrap();
            }
        }
        data.finish();
        let positive = tc.draw(gs::integers::<usize>().min_value(1).max_value(20));
        let negative = tc.draw(gs::integers::<usize>().min_value(1).max_value(20));
        let split = match split(&data, classes(positive, negative)) {
            Ok(split) => split,
            // A site with depths in both categories leaves the holdout of one
            // cell when the other cell's draw takes it. So the holdout can run
            // out, but only once the draw has taken every site of both
            // classes, which a class's rounded request exceeds by at most one.
            Err(error) => {
                assert!(error.to_string().contains("needs a holdout"), "{error:?}");
                let (pos_sites, neg_sites) = (sites.div_ceil(2) as usize, (sites / 2) as usize);
                assert!(pos_sites <= positive + 1, "{pos_sites} positive sites, {positive} drawn");
                assert!(neg_sites <= negative + 1, "{neg_sites} negative sites, {negative} drawn");
                return;
            }
        };
        #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss, reason = "small sites")]
        let sites_of = |matrix: &Matrix| -> HashSet<u32> {
            matrix.features.column(0).iter().map(|&site| site as u32).collect()
        };
        let (trained, held) = (sites_of(&split.train), sites_of(&split.holdout));
        assert!(trained.is_disjoint(&held), "{trained:?} and {held:?}");
    }

    fn class_of(holdout: &[usize]) -> ByLabel<usize> {
        classes(class_total(holdout, POS), class_total(holdout, NEG))
    }

    #[test]
    fn the_holdout_follows_the_population_ratio_not_the_kept_one() {
        let holdout = class_of(&holdout_shape(&cells(1_000, 99_000, 0, 0), &[100_000; 4]));
        let total = holdout.positive + holdout.negative;
        #[expect(clippy::cast_precision_loss, reason = "small counts")]
        let ratio = holdout.positive as f64 / total as f64;
        assert!((ratio - 0.01).abs() < 0.005, "holdout ratio was {ratio}");
        assert!(total <= MAX_HOLDOUT);
    }

    #[test]
    fn the_holdout_never_asks_for_more_than_a_class_has_left() {
        let holdout = class_of(&holdout_shape(&cells(500, 500, 0, 0), &[4, 900, 0, 0]));
        assert!(holdout.positive <= 4 && holdout.negative <= 900);
        assert!(holdout.positive + holdout.negative > 0);
    }

    #[test]
    fn even_the_holdout_fallback_stays_within_the_bound() {
        let holdout = holdout_shape(&[0; 4], &[0, MAX_HOLDOUT * 5, 0, 0]);
        assert_eq!(holdout, vec![0, MAX_HOLDOUT, 0, 0]);
    }

    /// A class rarer than one in twice the holdout size would round to no
    /// slot at all, and the calibration would then be fit on one class.
    #[test]
    fn a_rare_class_keeps_a_holdout_slot() {
        let holdout = class_of(&holdout_shape(&cells(3, 10_000_000, 0, 0), &[1, 500_000, 0, 0]));
        assert_eq!(holdout.positive, 1);
        assert!(holdout.negative > 0);
    }

    /// One rare site the training draw took leaves its category nothing to
    /// hold out; held to that category's share, the whole holdout would
    /// shrink to one row per class.
    #[test]
    fn an_exhausted_category_gives_its_share_to_the_others_of_its_class() {
        let holdout = holdout_shape(&cells(10_000, 990_000, 1, 0), &[5_000, 500_000, 0, 0]);
        assert_eq!(holdout, [1_000, 99_000, 0, 0]);
    }

    /// The holdout fits the leftovers and the bound and keeps a row for each
    /// class that has leftovers. With both classes left, it keeps the
    /// population's class ratio and, within a class, the shares of the
    /// categories with leftovers, up to rounding; and it is the largest such:
    /// the bound, or some category's leftovers up to rounding, stops it.
    #[hegel::test]
    fn the_holdout_is_the_largest_that_keeps_the_population_shares(tc: hegel::TestCase) {
        let categories = tc.draw(gs::integers::<usize>().min_value(1).max_value(8));
        let seen: Vec<u64> = (0..2 * categories)
            .map(|_| tc.draw(gs::integers::<u64>().max_value(10_000_000)))
            .collect();
        let leftover: Vec<usize> = (0..2 * categories)
            .map(|_| tc.draw(gs::integers::<usize>().max_value(300_000)))
            .collect();
        let holdout = holdout_shape(&seen, &leftover);
        assert_eq!(holdout.len(), leftover.len());
        assert!(holdout.iter().zip(&leftover).all(|(held, left)| held <= left));
        let size: usize = holdout.iter().sum();
        assert!(size <= MAX_HOLDOUT, "{holdout:?}");
        let total: u64 = seen.iter().sum();
        if total == 0 {
            return;
        }

        #[expect(clippy::cast_precision_loss, reason = "test counts are far below 2^52")]
        let real = |n: usize| n as f64;
        #[expect(clippy::cast_precision_loss, reason = "test counts are far below 2^52")]
        let real64 = |n: u64| n as f64;
        let in_class = |label| {
            (0..seen.len()).filter(move |&i| Cell::at(i).label == label).filter_map(|i| {
                Some((seen.get(i).copied()?, leftover.get(i).copied()?, holdout.get(i).copied()?))
            })
        };
        let live = |label| in_class(label).filter(|&(n, left, _)| n > 0 && left > 0);
        // With one class exhausted, Platt calibration fails whatever is held.
        let both_live = Label::ALL.into_iter().all(|label| live(label).next().is_some());
        for label in Label::ALL {
            let held = class_total(&holdout, label);
            let population: u64 = in_class(label).map(|(n, ..)| n).sum();
            let live_population: u64 = live(label).map(|(n, ..)| n).sum();
            assert_eq!(held > 0, live_population > 0, "{label:?} in {holdout:?}");
            assert!(
                in_class(label).all(|(n, left, h)| h == 0 || (n > 0 && left > 0)),
                "{holdout:?}"
            );
            if both_live {
                let expected = real(size) * real64(population) / real64(total);
                assert!(
                    (real(held) - expected).abs() <= 1.0,
                    "{label:?}: held {held}, population ratio gives {expected:.2}"
                );
            }
            for (n, _, h) in live(label) {
                let expected = real(held) * real64(n) / real64(live_population);
                assert!((real(h) - expected).abs() <= 1.0, "held {h}, share gives {expected:.2}");
            }
        }
        let full = Label::ALL
            .into_iter()
            .flat_map(live)
            .any(|(_, left, held)| held.saturating_add(3) >= left);
        assert!(!both_live || size + 1 >= MAX_HOLDOUT || full, "{holdout:?} of {leftover:?}");
    }

    #[test]
    fn a_holdout_with_no_population_counts_takes_what_is_there() {
        assert_eq!(holdout_shape(&[0; 4], &[3, 7, 0, 0]), vec![3, 7, 0, 0]);
    }

    /// The draw takes each cell's share of its class's request, never all of
    /// a cell, and holds out the population's mix of every cell.
    #[hegel::test]
    fn a_draw_takes_each_cells_share_and_holds_out_the_population(tc: hegel::TestCase) {
        let count =
            |min: usize, max: usize| tc.draw(gs::integers::<usize>().min_value(min).max_value(max));
        let sizes = [count(2, 300), count(2, 600), count(0, 100), count(0, 200)];
        let request = classes(count(1, 200), count(1, 400));
        let kinds: Vec<Cell> = sizes
            .iter()
            .enumerate()
            .flat_map(|(i, &n)| std::iter::repeat_n(Cell::at(i), n))
            .collect();
        let mut data = data_with(kinds.iter().map(|cell| (cell.label, cell.category)));
        data.finish();
        let split = split(&data, request).unwrap();

        let per_cell = |matrix: &Matrix| {
            let mut counts = [0usize; 4];
            for row in matrix.features.rows() {
                #[expect(
                    clippy::cast_possible_truncation,
                    clippy::cast_sign_loss,
                    reason = "row i holds i"
                )]
                let at = row.first().map(|&i| i as usize);
                let cell = at.and_then(|i| kinds.get(i)).unwrap();
                if let Some(n) = counts.get_mut(cell.index()) {
                    *n += 1;
                }
            }
            counts
        };
        let trained = per_cell(&split.train);
        let wanted = request.by_cell(data.seen_by_cell());
        for ((&drawn, &want), &n) in trained.iter().zip(&wanted).zip(&sizes) {
            assert_eq!(drawn, want.min(training_share(n)));
        }

        let holdout = per_cell(&split.holdout);
        let total_holdout: usize = holdout.iter().sum();
        assert!(total_holdout <= MAX_HOLDOUT);
        let held = class_of(&holdout);
        assert!(held.positive > 0 && held.negative > 0, "{holdout:?}");
        let population: usize = sizes.iter().sum();
        for (i, ((&held, &drawn), &n)) in holdout.iter().zip(&trained).zip(&sizes).enumerate() {
            assert!(held + drawn <= n, "cell {i} used {} of {n}", held + drawn);
            #[expect(clippy::cast_precision_loss, reason = "small counts")]
            let expected = total_holdout as f64 * n as f64 / population as f64;
            #[expect(clippy::cast_precision_loss, reason = "small counts")]
            let off = (held as f64 - expected).abs();
            assert!(
                off <= 2.5 || held == 1,
                "cell {i}: held {held}, population gives {expected:.1}"
            );
        }
    }

    #[test]
    fn a_small_model_still_leaves_a_holdout() {
        let mut labels = vec![POS; 5];
        labels.extend([NEG; 5]);
        let mut data = data_of(&labels);
        data.finish();
        let split = split(&data, classes(8_000, 20_000)).unwrap();
        assert!(split.train.features.nrows() > 0);
        assert_eq!(split.train.features.nrows(), split.train.labels.len());
        assert!(split.holdout.features.nrows() > 0);
        assert_eq!(split.holdout.features.nrows(), split.holdout.labels.len());
        assert!(split.train.features.nrows() + split.holdout.features.nrows() <= data.len());
    }
}
