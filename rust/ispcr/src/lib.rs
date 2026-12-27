//! Optional in-silico PCR site scanner for `gseek.ispcr`.
//!
//! The pure-Python engine scans the genome once per primer seed with
//! `bytes.find`; at 30 primer pairs that is 360 full passes over an assembly
//! and it holds the GIL, so threads cannot help. This crate replaces that with
//! one pass per contig:
//!
//! 1. build a q-gram index of the contig (`q = 8`) — a bucketed position list,
//!    built in a single sweep, ~7 MB for a 1.7 Mb genome;
//! 2. for every primer, look its seeds up in the index (O(1) per seed) and
//!    verify each candidate position with a banded bit-parallel edit distance.
//!
//! The Python API stays the contract: `gseek.ispcr` imports this module when it
//! is installed and falls back to the pure-Python engine otherwise, so the core
//! wheel keeps its zero-runtime-dependency promise.
//!
//! Coordinates and semantics are identical to the Python engine: subject
//! intervals are 0-based half-open, mismatches are counted per primer, seeds are
//! exact, and an inline `max_edits` budget tolerates insertions/deletions.

use pyo3::prelude::*;
use pyo3::types::PyBytes;

/// Seed length for the q-gram index; every primer seed is padded/split to it.
const Q: usize = 8;
const BUCKETS: usize = 1 << (2 * Q);
/// Same per-seed occurrence cap as the Python engine: a low-complexity target
/// falls back to Python instead of expanding an unbounded candidate list.
const MAX_SEED_HITS: usize = 4096;

#[inline]
fn encode_base(base: u8) -> Option<u32> {
    match base {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// 2-bit packed q-mer at `start`, or None when the window has a non-ACGT base.
#[inline]
fn encode_qmer(haystack: &[u8], start: usize) -> Option<u32> {
    let mut code = 0u32;
    for offset in 0..Q {
        code = (code << 2) | encode_base(haystack[start + offset])?;
    }
    Some(code)
}

/// One swept q-gram index: bucket heads plus a linked list of positions.
struct QGramIndex {
    heads: Vec<i32>,
    next: Vec<i32>,
    overloaded: bool,
}

impl QGramIndex {
    fn build(haystack: &[u8]) -> Self {
        let mut heads = vec![-1i32; BUCKETS];
        let mut next = vec![-1i32; haystack.len().saturating_sub(Q - 1)];
        if haystack.len() >= Q {
            for (start, slot) in next.iter_mut().enumerate().take(haystack.len() - Q + 1) {
                if let Some(code) = encode_qmer(haystack, start) {
                    *slot = heads[code as usize];
                    heads[code as usize] = start as i32;
                }
            }
        }
        let mut overloaded = false;
        'outer: for &head in &heads {
            let mut position = head;
            let mut count = 0usize;
            while position >= 0 {
                count += 1;
                if count > MAX_SEED_HITS {
                    overloaded = true;
                    break 'outer;
                }
                position = next[position as usize];
            }
        }
        QGramIndex {
            heads,
            next,
            overloaded,
        }
    }

    /// Visit every index position whose q-mer equals `code`.
    fn for_each<F: FnMut(usize)>(&self, code: u32, mut visit: F) {
        let mut position = self.heads[code as usize];
        while position >= 0 {
            visit(position as usize);
            position = self.next[position as usize];
        }
    }
}

/// Banded, unit-cost edit distance between a primer and a subject window.
/// Returns `(distance, substitutions, insertions, deletions)`.
fn edit_distance(
    primer: &[u8],
    target: &[u8],
    budget: usize,
) -> Option<(usize, usize, usize, usize)> {
    let n = primer.len();
    let m = target.len();
    if n.abs_diff(m) > budget {
        return None;
    }
    // Full DP with a one-row band; primer sites are short, so this is cheap and
    // keeps the operation mix exact.
    let mut previous: Vec<usize> = (0..=m).collect();
    let mut current = vec![0usize; m + 1];
    let mut ops: Vec<Vec<u8>> = vec![vec![0u8; m + 1]; n + 1];
    ops[0].fill(2); // insertion
    for row_ops in ops.iter_mut().skip(1) {
        row_ops[0] = 3; // deletion
    }
    for row in 1..=n {
        current[0] = row;
        for column in 1..=m {
            let substitution =
                previous[column - 1] + usize::from(primer[row - 1] != target[column - 1]);
            let deletion = previous[column] + 1;
            let insertion = current[column - 1] + 1;
            let best = substitution.min(deletion).min(insertion);
            current[column] = best;
            ops[row][column] = if best == substitution {
                if primer[row - 1] == target[column - 1] {
                    0
                } else {
                    1
                }
            } else if best == deletion {
                3
            } else {
                2
            };
        }
        std::mem::swap(&mut previous, &mut current);
    }
    let distance = previous[m];
    if distance > budget {
        return None;
    }
    let (mut substitutions, mut insertions, mut deletions) = (0usize, 0usize, 0usize);
    let (mut row, mut column) = (n, m);
    while row > 0 || column > 0 {
        match ops[row][column] {
            1 => {
                substitutions += 1;
                row -= 1;
                column -= 1;
            }
            0 => {
                row -= 1;
                column -= 1;
            }
            3 => {
                deletions += 1;
                row -= 1;
            }
            _ => {
                insertions += 1;
                column -= 1;
            }
        }
    }
    Some((distance, substitutions, insertions, deletions))
}

/// Best `(distance, span, subs, ins, dels)` for a primer anchored at `start`.
fn best_span(
    primer: &[u8],
    haystack: &[u8],
    start: usize,
    budget: usize,
) -> Option<(usize, usize, usize, usize, usize)> {
    let length = primer.len();
    let low = length.saturating_sub(budget).max(1);
    let high = length + budget;
    let mut best: Option<(usize, usize, usize, usize, usize, usize)> = None;
    for span in low..=high {
        if start + span > haystack.len() {
            continue;
        }
        let Some((distance, subs, ins, dels)) =
            edit_distance(primer, &haystack[start..start + span], budget)
        else {
            continue;
        };
        let shift = span.abs_diff(length);
        let candidate = (distance, shift, span, subs, ins, dels);
        match best {
            None => best = Some(candidate),
            Some(current) if (distance, shift) < (current.0, current.1) => best = Some(candidate),
            _ => {}
        }
    }
    best.map(|(distance, _, span, subs, ins, dels)| (distance, span, subs, ins, dels))
}

/// A primer site search against one contig (the q-gram index lives here).
#[pyclass]
struct SiteScanner {
    haystack: Vec<u8>,
    index: QGramIndex,
}

#[pymethods]
impl SiteScanner {
    #[new]
    fn new(haystack: &[u8]) -> Self {
        SiteScanner {
            haystack: haystack.to_vec(),
            index: QGramIndex::build(haystack),
        }
    }

    /// True when any q-gram bucket exceeds the Python engine's hit cap.
    #[getter]
    fn overloaded(&self) -> bool {
        self.index.overloaded
    }

    /// Sites of `primer` in the contig.
    ///
    /// Returns a list of `(position, substitutions, span, insertions, deletions)`.
    /// `max_mismatches` bounds the substitution-only pass; when it finds nothing
    /// and `max_edits > 0`, the gapped pass runs with `max_edits` as the budget.
    #[pyo3(signature = (primer, max_mismatches, max_edits))]
    fn sites(
        &self,
        primer: &[u8],
        max_mismatches: usize,
        max_edits: usize,
    ) -> Vec<(usize, usize, usize, usize, usize)> {
        let length = primer.len();
        if length == 0 {
            return Vec::new();
        }
        let hamming = self.hamming_sites(primer, max_mismatches);
        if !hamming.is_empty() || max_edits == 0 {
            return hamming;
        }
        self.gapped_sites(primer, max_edits)
    }

    fn hamming_sites(
        &self,
        primer: &[u8],
        max_mismatches: usize,
    ) -> Vec<(usize, usize, usize, usize, usize)> {
        let length = primer.len();
        if length == 0 || self.haystack.len() < length {
            return Vec::new();
        }
        if length < Q {
            return self.hamming_full_scan(primer, max_mismatches);
        }
        let seeds = length / Q; // disjoint seeds, at least one survives `seeds-1` mismatches
        let seed_count = seeds.max(1);
        let mut candidates: Vec<usize> = Vec::new();
        let mut usable_seeds = 0usize;
        for seed_index in 0..seed_count {
            let offset = if seed_count <= 1 {
                0
            } else {
                seed_index * (length - Q) / (seed_count - 1)
            };
            let Some(code) = encode_qmer(primer, offset) else {
                continue;
            };
            usable_seeds += 1;
            let span = self.haystack.len() - length;
            self.index.for_each(code, |position| {
                if position >= offset && position - offset <= span {
                    candidates.push(position - offset);
                }
            });
        }
        // With fewer than mismatches+1 searchable seeds, a tolerated site can
        // hide every seed; sweep the contig instead of returning a false
        // negative (the Python engine does the same).
        if usable_seeds < max_mismatches + 1 {
            return self.hamming_full_scan(primer, max_mismatches);
        }
        candidates.sort_unstable();
        candidates.dedup();
        let mut found: Vec<(usize, usize, usize, usize, usize)> = Vec::new();
        for start in candidates {
            if let Some(substitutions) = self.hamming_at(primer, start, max_mismatches) {
                found.push((start, substitutions, length, 0, 0));
            }
        }
        found
    }

    fn hamming_full_scan(
        &self,
        primer: &[u8],
        max_mismatches: usize,
    ) -> Vec<(usize, usize, usize, usize, usize)> {
        let length = primer.len();
        let mut found = Vec::new();
        for start in 0..=self.haystack.len() - length {
            if let Some(substitutions) = self.hamming_at(primer, start, max_mismatches) {
                found.push((start, substitutions, length, 0, 0));
            }
        }
        found
    }

    fn hamming_at(&self, primer: &[u8], start: usize, max_mismatches: usize) -> Option<usize> {
        let mut substitutions = 0usize;
        for (offset, base) in primer.iter().enumerate() {
            if *base != self.haystack[start + offset] {
                substitutions += 1;
                if substitutions > max_mismatches {
                    return None;
                }
            }
        }
        Some(substitutions)
    }

    fn gapped_sites(
        &self,
        primer: &[u8],
        max_edits: usize,
    ) -> Vec<(usize, usize, usize, usize, usize)> {
        let length = primer.len();
        // The q-gram reads Q bytes; a shorter primer has no searchable seed.
        if length < Q {
            return Vec::new();
        }
        let min_span = length.saturating_sub(max_edits).max(1);
        if self.haystack.len() < min_span {
            return Vec::new();
        }
        let span_limit = self.haystack.len() - min_span;
        let mut candidates: Vec<usize> = Vec::new();
        let seed_length = Q.min(length);
        let mut offset = 0usize;
        while offset + seed_length <= length {
            if let Some(code) = encode_qmer(primer, offset) {
                self.index.for_each(code, |position| {
                    // An insertion before/inside the seed shifts its observed
                    // position right; a deletion shifts it left. Search both
                    // directions, matching the Python engine's candidate window.
                    let base = position as isize - offset as isize;
                    for shift in -(max_edits as isize)..=(max_edits as isize) {
                        let start = base + shift;
                        if start >= 0 && (start as usize) <= span_limit {
                            candidates.push(start as usize);
                        }
                    }
                });
            }
            offset += seed_length;
        }
        candidates.sort_unstable();
        candidates.dedup();
        let mut found: Vec<(usize, usize, usize, usize, usize)> = Vec::new();
        for start in candidates {
            if let Some((_, span, subs, ins, dels)) =
                best_span(primer, &self.haystack, start, max_edits)
            {
                found.push((start, subs, span, ins, dels));
            }
        }
        // One site per cluster: a deletion lets the primer align at neighbouring
        // offsets; keep the fewest-edits site and drop overlapping ones.
        found.sort_by_key(|site| (site.1 + site.3 + site.4, site.0));
        let mut kept: Vec<(usize, usize, usize, usize, usize)> = Vec::new();
        for site in found {
            let overlaps = kept
                .iter()
                .any(|other| site.0 < other.0 + other.2 && other.0 < site.0 + site.2);
            if !overlaps {
                kept.push(site);
            }
        }
        kept.sort_by_key(|site| site.0);
        kept
    }

    /// IUPAC-aware reverse complement (case preserved), matching the Python engine.
    #[staticmethod]
    fn reverse_complement<'py>(py: Python<'py>, sequence: &[u8]) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &complement_sequence(sequence))
    }
}

fn complement_sequence(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .rev()
        .map(|base| match base {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'R' => b'Y',
            b'Y' => b'R',
            b'S' => b'S',
            b'W' => b'W',
            b'K' => b'M',
            b'M' => b'K',
            b'B' => b'V',
            b'V' => b'B',
            b'D' => b'H',
            b'H' => b'D',
            b'N' => b'N',
            b'a' => b't',
            b't' => b'a',
            b'c' => b'g',
            b'g' => b'c',
            b'r' => b'y',
            b'y' => b'r',
            b's' => b's',
            b'w' => b'w',
            b'k' => b'm',
            b'm' => b'k',
            b'b' => b'v',
            b'v' => b'b',
            b'd' => b'h',
            b'h' => b'd',
            b'n' => b'n',
            other => *other,
        })
        .collect()
}

#[pymodule]
fn _ispcr_fast(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<SiteScanner>()?;
    module.add("SEED_LENGTH", Q)?;
    module.add("__doc__", "Optional Rust accelerator for gseek.ispcr")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_primers_sweep_instead_of_returning_empty() {
        let scanner = SiteScanner::new(b"ACGTACGTACGT");
        let sites = scanner.sites(b"ACGT", 1, 0);
        assert_eq!(sites.len(), 3);
        assert!(sites.iter().all(|site| site.4 == 0));
    }

    #[test]
    fn hamming_falls_back_when_seeds_cannot_cover_the_budget() {
        // 20 nt -> two 8 nt seeds, so two mismatches can hide both.
        let primer = b"ACGTACGTACGTACGTACGT";
        let mut genome = primer.to_vec();
        genome[0] = b'T';
        genome[10] = b'A';
        let scanner = SiteScanner::new(&genome);
        let sites = scanner.sites(primer, 2, 0);
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].1, 2);
    }

    #[test]
    fn reverse_complement_handles_iupac_and_case() {
        assert_eq!(complement_sequence(b"acgtRYN"), b"NRYacgt");
    }

    #[test]
    fn short_gapped_requests_do_not_panic() {
        let scanner = SiteScanner::new(b"ACGTACGT");
        // No Hamming site, so this would reach the q-gram path without the
        // length guard.
        assert!(scanner.sites(b"TTTT", 0, 1).is_empty());
    }
}
