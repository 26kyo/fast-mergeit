//! Exact port of `checkmatch`, `compbase`, `flipalleles`, and histogram tracking from `mergeit.c`.

#[derive(Debug, Clone, Copy, Default)]
pub struct MatchHistogram {
    pub x_strandcheck: u64, // -1: X allele and strandcheck
    pub at_cg_strand: u64,  // -2: A/T or C/G and strandcheck
    pub mismatch: u64,      //  0: Allele mismatch
    pub ok_no_flip: u64,    //  1: SNP OK (no flip)
    pub ok_flip: u64,       //  2: SNP OK (flip)
}

impl MatchHistogram {
    #[inline]
    pub fn record(&mut self, code: i32) {
        match code {
            -1 => self.x_strandcheck += 1,
            -2 => self.at_cg_strand += 1,
            0 => self.mismatch += 1,
            1 => self.ok_no_flip += 1,
            2 => self.ok_flip += 1,
            _ => {}
        }
    }

    pub fn print_report(&self) {
        println!();
        println!();
        println!("Histogram of checkmatch return codes");
        let entries = [
            (-1, self.x_strandcheck, "X allele and strandcheck"),
            (-2, self.at_cg_strand, "A/T or C/G and strandcheck"),
            (0, self.mismatch, "Allele mismatch"),
            (1, self.ok_no_flip, "SNP OK (no flip)"),
            (2, self.ok_flip, "SNP OK (flip)"),
        ];
        let mut tot = 0u64;
        for (kode, count, label) in entries {
            if count > 0 {
                println!("kode: {kode:4} {count:6}  {label}");
                tot += count;
            }
        }
        println!("total:{:4} {:10}", "", tot);
        println!();
    }
}

#[inline]
pub fn compbase(x: u8) -> u8 {
    match x {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => x,
    }
}

/// Exact port of `checkmatch` (`src/mergeit.c` v7.0.2).
/// Note: mutates `alleles1[1]` when `alleles1[1] == b'X'` and a match is found, matching C behavior.
#[inline]
pub fn checkmatch(
    alleles1: &mut [u8; 2],
    alleles2: [u8; 2],
    docheck: bool,
    strandcheck: bool,
    polarmode: bool,
) -> i32 {
    if !docheck {
        return 1;
    }

    let a1 = alleles1[0].to_ascii_uppercase();
    let a2 = alleles1[1].to_ascii_uppercase();
    let mut b1 = alleles2[0].to_ascii_uppercase();
    let mut b2 = alleles2[1].to_ascii_uppercase();

    if a1 == b'X' && a2 == b'X' && strandcheck {
        return -1;
    }

    if strandcheck {
        if (a1 == b'A' && a2 == b'T')
            || (a1 == b'T' && a2 == b'A')
            || (a1 == b'C' && a2 == b'G')
            || (a1 == b'G' && a2 == b'C')
            || (b1 == b'A' && b2 == b'T')
            || (b1 == b'T' && b2 == b'A')
            || (b1 == b'C' && b2 == b'G')
            || (b1 == b'G' && b2 == b'C')
        {
            return -2;
        }
    }

    if polarmode {
        if (a1 == b1 && a2 == b2) || (a1 == b1 && b2 == b'X') {
            return 1;
        }
        b1 = compbase(b1);
        b2 = compbase(b2);
        if a1 == b1 && a2 == b2 {
            return 1;
        }
        return -1;
    }

    if a1 == b1 && a2 == b'X' {
        alleles1[1] = b2;
        return 1;
    }
    if a1 == b2 && a2 == b'X' {
        alleles1[1] = b1;
        return 2;
    }

    if a1 == b1 && a2 == b2 {
        return 1;
    }
    if a1 == b2 && a2 == b1 {
        return 2;
    }

    if a1 == b1 && b2 == b'X' {
        return 1;
    }
    if a2 == b1 && b2 == b'X' {
        return 2;
    }

    if !strandcheck {
        return 0;
    }

    b1 = compbase(b1);
    b2 = compbase(b2);

    if a1 == b1 && a2 == b'X' {
        alleles1[1] = b2;
        return 1;
    }
    if a1 == b2 && a2 == b'X' {
        alleles1[1] = b1;
        return 2;
    }

    if a1 == b1 && a2 == b2 {
        return 1;
    }
    if a1 == b2 && a2 == b1 {
        return 2;
    }

    if a1 == b1 && b2 == b'X' {
        return 1;
    }
    if a2 == b1 && b2 == b'X' {
        return 2;
    }

    0
}

#[inline]
pub fn flip_geno(g: u8, phased: bool) -> Result<u8, String> {
    if g >= 3 {
        return Ok(3);
    }
    if phased {
        if g > 1 {
            return Err("genotype > 1 in phased file".to_string());
        }
        Ok(1 - g)
    } else {
        Ok(2 - g)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checkmatch_cases() {
        let mut a = [b'A', b'C'];
        assert_eq!(checkmatch(&mut a, [b'A', b'C'], true, true, false), 1);
        assert_eq!(checkmatch(&mut a, [b'C', b'A'], true, true, false), 2);
        assert_eq!(checkmatch(&mut a, [b'T', b'G'], true, true, false), 1);
        assert_eq!(checkmatch(&mut a, [b'G', b'T'], true, true, false), 2);
        assert_eq!(checkmatch(&mut a, [b'T', b'G'], true, false, false), 0);

        let mut at = [b'A', b'T'];
        assert_eq!(checkmatch(&mut at, [b'A', b'T'], true, true, false), -2);
        assert_eq!(checkmatch(&mut at, [b'T', b'A'], true, false, false), 2);

        let mut x1 = [b'A', b'X'];
        assert_eq!(checkmatch(&mut x1, [b'G', b'A'], true, false, false), 2);
        assert_eq!(x1, [b'A', b'G']);
    }
}
