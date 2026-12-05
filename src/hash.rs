//! AdmixTools-compatible string/array hashes and a fast flat SNP-ID index.

/// Exact port of AdmixTools `hashit` (`src/admutils.c`).
#[inline]
pub fn hashit(bytes: &[u8]) -> i32 {
    let mut hash: i32 = 0;
    for &b in bytes {
        hash = hash.wrapping_mul(23).wrapping_add((b as i8) as i32);
    }
    hash
}

/// Exact port of AdmixTools `hasharr` (`src/admutils.c`).
#[inline]
pub fn hasharr<'a, I>(items: I) -> i32
where
    I: IntoIterator<Item = &'a [u8]>,
{
    let mut hash: i32 = 0;
    for item in items {
        hash = hash_step(hash, item);
    }
    hash
}

/// One step of `hasharr`, allowing incremental hash computation without buffering all IDs.
#[inline]
pub fn hash_step(acc: i32, item: &[u8]) -> i32 {
    acc.wrapping_mul(17) ^ hashit(item)
}

#[inline]
pub(crate) fn fx_hash64(bytes: &[u8]) -> u64 {
    const K: u64 = 0x517c_c1b7_2722_0a95;
    let mut h: u64 = 0;
    let mut i = 0;
    while i + 8 <= bytes.len() {
        let mut word = [0u8; 8];
        word.copy_from_slice(&bytes[i..i + 8]);
        h = (h.rotate_left(5) ^ u64::from_le_bytes(word)).wrapping_mul(K);
        i += 8;
    }
    while i < bytes.len() {
        h = (h.rotate_left(5) ^ (bytes[i] as u64)).wrapping_mul(K);
        i += 1;
    }
    h ^ (h >> 32)
}

/// Contiguous byte arena storing all reference SNP IDs with `u32` end offsets.
pub struct SnpIdArena {
    bytes: Vec<u8>,
    ends: Vec<u32>,
}

impl SnpIdArena {
    pub fn with_capacity(n_snps: usize) -> Self {
        Self {
            bytes: Vec::with_capacity(n_snps.saturating_mul(20)),
            ends: Vec::with_capacity(n_snps),
        }
    }

    #[inline]
    pub fn push(&mut self, id: &[u8]) -> u32 {
        let idx = self.ends.len() as u32;
        self.bytes.extend_from_slice(id);
        assert!(
            self.bytes.len() <= u32::MAX as usize,
            "SnpIdArena byte buffer exceeded 4 GiB"
        );
        self.ends.push(self.bytes.len() as u32);
        idx
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.ends.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }

    #[inline]
    pub fn get(&self, idx: usize) -> &[u8] {
        let start = if idx == 0 {
            0
        } else {
            self.ends[idx - 1] as usize
        };
        let end = self.ends[idx] as usize;
        &self.bytes[start..end]
    }

    /// Check up to 16 sequential entries starting at `*cursor` before falling back to hashing.
    #[inline]
    pub fn find_near(&self, cursor: &mut usize, key: &[u8]) -> Option<usize> {
        let end = (*cursor + 16).min(self.ends.len());
        for i in *cursor..end {
            if self.get(i) == key {
                *cursor = i + 1;
                return Some(i);
            }
        }
        None
    }

    /// Rebuild a compact arena reordered by `order`.
    pub fn reorder(&self, order: &[u32]) -> Self {
        let mut out = Self {
            bytes: Vec::with_capacity(self.bytes.len()),
            ends: Vec::with_capacity(order.len()),
        };
        for &idx in order {
            out.push(self.get(idx as usize));
        }
        out
    }
}

/// Open-addressed flat hash table mapping SNP ID bytes -> `u32` index in `SnpIdArena`,
/// storing a 32-bit hash tag in the upper half of each `u64` slot to filter misses before
/// touching `arena`.
pub struct IdIndex {
    slots: Vec<u64>,
    mask: usize,
}

impl IdIndex {
    pub fn build(arena: &SnpIdArena) -> Self {
        let n = arena.len();
        assert!(n < u32::MAX as usize, "too many SNPs for u32 index");
        let cap = (n.saturating_mul(2)).max(16).next_power_of_two();
        let mask = cap - 1;
        let mut slots = vec![u64::MAX; cap];

        for i in 0..n {
            let id = arena.get(i);
            let h = fx_hash64(id);
            let tag = (h >> 32) as u32;
            let mut pos = (h as usize) & mask;
            loop {
                let cur = slots[pos];
                if cur == u64::MAX {
                    slots[pos] = ((tag as u64) << 32) | (i as u64);
                    break;
                }
                let cur_tag = (cur >> 32) as u32;
                let cur_idx = cur as u32 as usize;
                // Keep first occurrence (matching AdmixTools `snpindex` / `xsearch` behavior)
                if cur_tag == tag && arena.get(cur_idx) == id {
                    break;
                }
                pos = (pos + 1) & mask;
            }
        }

        Self { slots, mask }
    }

    #[inline]
    pub fn find(&self, arena: &SnpIdArena, key: &[u8]) -> Option<usize> {
        let h = fx_hash64(key);
        let tag = (h >> 32) as u32;
        let mut pos = (h as usize) & self.mask;
        loop {
            let cur = self.slots[pos];
            if cur == u64::MAX {
                return None;
            }
            if (cur >> 32) as u32 == tag {
                let idx = cur as u32 as usize;
                if arena.get(idx) == key {
                    return Some(idx);
                }
            }
            pos = (pos + 1) & self.mask;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hash_vectors_match_c() {
        // (((114*23+115)*23+49)*23+50)*23+51 = 33328201
        assert_eq!(hashit(b"rs123"), 33_328_201);
        let h1 = hashit(b"IND1");
        let h2 = hashit(b"IND2");
        assert_eq!(
            hasharr([b"IND1".as_slice(), b"IND2".as_slice()]),
            h1.wrapping_mul(17) ^ h2
        );
    }

    #[test]
    fn arena_and_index_lookup() {
        let mut arena = SnpIdArena::with_capacity(4);
        assert_eq!(arena.push(b"snpA"), 0);
        assert_eq!(arena.push(b"snpB"), 1);
        assert_eq!(arena.push(b"snpA"), 2);
        let idx = IdIndex::build(&arena);
        assert_eq!(idx.find(&arena, b"snpA"), Some(0));
        assert_eq!(idx.find(&arena, b"snpB"), Some(1));
        assert_eq!(idx.find(&arena, b"snpC"), None);
    }
}
