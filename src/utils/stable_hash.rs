/// A hash whose output is fixed across runs, platforms and Rust versions,
/// unlike std's and Fx's hashers: FNV-1a, then the splitmix64 finaliser, as
/// FNV's low bits mix poorly. For draws that must repeat exactly, such as
/// which reads a seed keeps.
pub fn stable_hash<'a>(bytes: impl IntoIterator<Item = &'a u8>) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    for &byte in bytes {
        hash = (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3);
    }
    hash ^= hash >> 30;
    hash = hash.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    hash ^= hash >> 27;
    hash = hash.wrapping_mul(0x94d0_49bb_1331_11eb);
    hash ^ (hash >> 31)
}

/// `hash` as a uniform draw from `[0, 1)`: its top 53 bits, an `f64`'s
/// precision.
pub fn unit_interval(hash: u64) -> f64 {
    #[expect(clippy::cast_precision_loss, reason = "53 bits fit an f64 exactly")]
    let top = (hash >> 11) as f64;
    top / 9_007_199_254_740_992.0
}

/// Whether `hash`, read as a uniform draw from `[0, 1)`, falls below `share`.
pub fn hash_below(hash: u64, share: f64) -> bool {
    unit_interval(hash) < share
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_hash_is_pinned() {
        // A changed value changes which reads a seeded run keeps.
        assert_eq!(stable_hash(b"read1"), 0x7c1c_a1eb_11f7_cdb8);
    }

    #[test]
    fn a_share_of_one_keeps_everything_and_zero_nothing() {
        for hash in [0, 1, u64::MAX / 2, u64::MAX] {
            assert!(hash_below(hash, 1.0));
            assert!(!hash_below(hash, 0.0));
        }
        assert!(hash_below(u64::MAX / 4, 0.5));
        assert!(!hash_below(u64::MAX / 4 * 3, 0.5));
    }
}
