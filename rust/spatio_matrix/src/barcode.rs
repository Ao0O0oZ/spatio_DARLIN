//! V2 three-segment read decoder. The common case needs just two linker
//! searches and three sequence lookups. Rescue damaged linkers with 8-mer seeds.
use super::*;
use std::{collections::HashMap, fs};
const START: [usize; 3] = [0, 22, 48];
const LINKS: [&[u8]; 2] = [b"TACGT", b"CGACTC"];
pub type Spot = [u16; 3];
pub type Umi = [u8; 12];
pub fn name(spot: Spot) -> String {
    let [a, b, c] = spot.map(|n| if n >= 384 { 'B' } else { 'A' });
    format!(
        "V2{a}bc1_{}-V2{b}bc2_{}-V2{c}bc3_{}",
        spot[0] % 384 + 1,
        spot[1] % 384 + 1,
        spot[2] % 384 + 1
    )
}
pub fn unpad(u: &Umi) -> &[u8] {
    &u[..u.iter().position(|&c| c == 0).unwrap_or(12)]
}
fn key(s: &[u8]) -> Option<usize> {
    let mut k = 0;
    for &c in s {
        k = k * 4
            + match c {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return None,
            };
    }
    Some(k)
}
fn id(s: &str) -> Result<usize> {
    let (p, n) = s
        .split_once('_')
        .ok_or_else(|| anyhow::anyhow!("invalid V2 reference"))?;
    let number = n.parse::<usize>()?;
    ensure!(
        p.len() == 6 && p.is_ascii() && (1..=384).contains(&number),
        "bad barcode ID"
    );
    let segment = p[5..].parse::<usize>()?;
    ensure!((1..=3).contains(&segment), "invalid segment");
    let id = (segment - 1) * 768 + usize::from(p.as_bytes()[2] == b'B') * 384 + number - 1;
    Ok(id)
}

pub struct Decoder {
    seq: Vec<Vec<u8>>,
    prefix: Vec<i32>,
    exact: HashMap<Vec<u8>, usize>,
    seeds: Vec<Vec<(usize, usize)>>,
}
#[derive(Clone, Copy)]
struct Hit {
    id: usize,
    start: i32,
    end: usize,
}
impl Decoder {
    pub fn load(dir: &Path) -> Result<Self> {
        let mut d = Self {
            seq: vec![vec![]; 2304],
            prefix: vec![0; 768],
            exact: HashMap::new(),
            seeds: vec![vec![]; 65536],
        };
        let fasta = fs::read_to_string(dir.join("BCV2ABbcs.fa"))?;
        let mut lines = fasta.lines();
        while let Some(header) = lines.next() {
            let i = id(header
                .strip_prefix('>')
                .ok_or_else(|| anyhow::anyhow!("invalid FASTA header"))?)?;
            ensure!(d.seq[i].is_empty(), "duplicate V2 sequence {header}");
            let raw = lines.next().unwrap_or_default();
            let s = raw.trim_start_matches('N').as_bytes();
            let len = if i < 768 {
                17
            } else if i % 768 < 384 {
                19
            } else {
                21
            };
            ensure!(
                s.len() == len && key(s).is_some(),
                "bad barcode reference {header}"
            );
            if i < 768 {
                d.prefix[i] = (raw.len() - s.len()) as i32;
            }
            d.seq[i] = s.to_vec();
            d.exact.insert(s.to_vec(), i);
        }
        ensure!(d.seq.iter().all(|s| !s.is_empty()), "missing V2 sequences");
        for line in fs::read_to_string(dir.join("BCV2AB.Sk8.kmerfile"))?.lines() {
            let mut f = line.split_whitespace();
            let word = f.next().unwrap_or_default().as_bytes();
            ensure!(word.len() == 8, "invalid seed");
            let k = key(word).ok_or_else(|| anyhow::anyhow!("invalid seed"))?;
            let n: usize = f.next().unwrap_or_default().parse()?;
            for _ in 0..n {
                let label = f.next().unwrap_or_default();
                let pos: usize = f.next().unwrap_or_default().parse()?;
                if matches!(label, "ssp" | "polyT" | "read1") {
                    continue;
                }
                let i = id(label)?;
                ensure!(
                    pos > START[i / 768] && pos <= START[i / 768] + d.seq[i].len() - 7,
                    "bad seed position"
                );
                d.seeds[k].push((i, pos - 1 - START[i / 768]));
            }
            ensure!(f.next().is_none(), "unexpected columns in V2 seed table");
        }
        ensure!(d.seeds.iter().any(|v| !v.is_empty()), "empty V2 seed table");
        Ok(d)
    }
    fn first(&self, i: usize, start: i32) -> Option<usize> {
        let a = i % 384;
        let x = self.prefix[a].abs_diff(start);
        let y = self.prefix[a + 384].abs_diff(start);
        if x == 0 || x < y {
            Some(a)
        } else if y < x {
            Some(a + 384)
        } else {
            None
        }
    }
    fn direct(&self, j: usize, s: &[u8], start: usize) -> Option<Hit> {
        let mut matched = self.exact.get(s).copied();
        if j == 2 && matched.is_none() {
            matched = self.exact.get(&s[..19]).copied();
        }
        if matched.is_none() {
            'words: for word in s.windows(8).step_by(4) {
                let Some(k) = key(word) else { continue };
                for &(i, _) in &self.seeds[k] {
                    if i / 768 != j || (j == 1 && (s.len() > 19) != (i % 768 >= 384)) {
                        continue;
                    }
                    let target = &self.seq[i];
                    let query = if j == 2 { &s[..target.len()] } else { s };
                    let common = target.iter().zip(query).take_while(|(x, y)| x == y).count();
                    let ok = match query.len().cmp(&target.len()) {
                        std::cmp::Ordering::Equal => {
                            common < query.len() && query[common + 1..] == target[common + 1..]
                        }
                        std::cmp::Ordering::Less => query[common..] == target[common + 1..],
                        std::cmp::Ordering::Greater => query[common + 1..] == target[common..],
                    };
                    if ok {
                        matched = Some(i);
                        break 'words;
                    }
                }
            }
        }
        let mut i = matched?;
        if j == 0 {
            i = self.first(i, start as i32)?;
        }
        Some(Hit {
            id: i,
            start: start as i32,
            end: start + if j == 2 { self.seq[i].len() } else { s.len() },
        })
    }
    fn rescue(&self, j: usize, s: &[u8], expected: Option<usize>, prev: usize) -> Option<Hit> {
        let (lo, hi) = if expected.is_some() {
            [(0, 22), (19, 50), (44, 73)][j]
        } else {
            (0, 100)
        };
        let mut candidates = HashMap::<usize, Vec<(usize, usize)>>::new();
        for (offset, w) in s.get(lo..hi.min(s.len()))?.windows(8).enumerate() {
            let Some(k) = key(w) else { continue };
            for &(i, p) in &self.seeds[k] {
                if i / 768 == j && (offset + lo).abs_diff(START[j] + p) <= 15 {
                    candidates.entry(i).or_default().push((p, lo + offset));
                }
            }
        }
        let mut ranks = HashMap::<usize, usize>::new();
        for (&i, h) in &candidates {
            let v = ranks.entry(i % 384).or_default();
            *v = (*v).max(h.len());
        }
        let mut ranks: Vec<_> = ranks.into_iter().collect();
        ranks.sort_unstable_by(|(a, n), (b, m)| {
            m.cmp(n)
                .then_with(|| (a + 1).to_string().cmp(&(b + 1).to_string()))
        });
        for (base, _) in ranks {
            let mut options = Vec::new();
            for i in [base + 384 + j * 768, base + j * 768] {
                let Some(seeds) = candidates.get(&i) else {
                    continue;
                };
                if let Some((start, end)) = align(&self.seq[i], s, seeds) {
                    if j == 0 {
                        if let Some(id) = self.first(i, start) {
                            return Some(Hit { id, start, end });
                        }
                        if expected.is_some() {
                            return None;
                        }
                    } else {
                        options.push(Hit { id: i, start, end });
                    }
                }
            }
            match options.as_slice() {
                [] => continue,
                [one] => return Some(*one),
                [a, b] => {
                    if let Some(x) = expected {
                        let x = x as i32;
                        if a.start == b.start {
                            return None;
                        }
                        if a.start == x {
                            return Some(*a);
                        }
                        if b.start == x {
                            return Some(*b);
                        }
                        if a.start < x && b.start < x {
                            return Some(if a.start > b.start { *a } else { *b });
                        }
                        return None;
                    }
                    let link = LINKS[j - 1];
                    let score = |hit: Hit| {
                        let end = hit.start.max(0) as usize;
                        // A negative V2 substring length counts back from the read end.
                        let start = prev.max(end.saturating_sub(link.len()));
                        let end = if start > end {
                            s.len().saturating_sub(start - end)
                        } else {
                            end
                        };
                        distance(link, s.get(start..end).unwrap_or_default())
                    };
                    let (da, db) = (score(*a), score(*b));
                    if da == db {
                        return None;
                    }
                    return Some(if da < db { *a } else { *b });
                }
                _ => unreachable!(),
            }
        }
        None
    }
    pub fn decode(&self, s: &[u8]) -> Option<(Spot, Umi)> {
        let mut hits = [None; 3];
        if let Some((a, b)) = linkers(s) {
            let starts = [a - 17, a + 5, b + 6];
            for (j, (&start, end)) in starts.iter().zip([a, b, b + 27]).enumerate() {
                hits[j] = self
                    .direct(j, &s[start..end], start)
                    .or_else(|| self.rescue(j, s, Some(start), 0));
            }
        }
        if hits.iter().all(Option::is_none) {
            let mut prev = 0;
            for (j, h) in hits.iter_mut().enumerate() {
                let hit = self.rescue(j, s, None, prev)?;
                *h = Some(hit);
                prev = hit.end;
            }
        }
        let [a, b, c] = hits;
        let (a, b, c) = (a?, b?, c?);
        // Exact lookup spans all segments. Reject repeated or misplaced
        // segments before converting their IDs to within-segment numbers.
        if a.id / 768 != 0 || b.id / 768 != 1 || c.id / 768 != 2 {
            return None;
        }
        let spot = [a, b, c].map(|h| (h.id % 768) as u16);
        let mut umi = [0; 12];
        let bases = s.get(c.end..s.len().min(c.end + 12)).unwrap_or_default();
        if bases.contains(&b'N') || (bases.len() == 12 && bases.iter().all(|x| *x == bases[0])) {
            return None;
        }
        if bases.is_empty() {
            // A truncated read leaves only the reported start in the V2 UMI field.
            let pos = (c.end + 1).to_string();
            umi[..pos.len()].copy_from_slice(pos.as_bytes());
        } else {
            umi[..bases.len()].copy_from_slice(bases);
        }
        Some((spot, umi))
    }
}
fn linkers(s: &[u8]) -> Option<(usize, usize)> {
    if s.len() < 79 {
        return None;
    }
    for a in (17..=s.len() - 62).rev() {
        if &s[a..a + 5] != LINKS[0] {
            continue;
        }
        for b in (a + 23..=(a + 27).min(s.len() - 39)).rev() {
            if &s[b..b + 6] == LINKS[1] {
                return (b + 39 < 120).then_some((a, b));
            }
        }
    }
    None
}

// Score small gaps between adjacent segments.
fn distance(a: &[u8], b: &[u8]) -> usize {
    let mut cost: Vec<_> = (0..=b.len()).collect();
    for (i, x) in a.iter().enumerate() {
        let mut diag = cost[0];
        cost[0] = i + 1;
        for (j, y) in b.iter().enumerate() {
            let v = (cost[j].min(cost[j + 1]) + 1).min(diag + usize::from(x != y));
            diag = cost[j + 1];
            cost[j + 1] = v;
        }
    }
    cost[b.len()]
}

// Extend contiguous seed runs anchored at one end with at most one edit.
fn align(t: &[u8], s: &[u8], seeds: &[(usize, usize)]) -> Option<(i32, usize)> {
    let mut k = 0;
    while k < seeds.len() {
        let (p, q) = seeds[k];
        k += 1;
        while k < seeds.len() && seeds[k] == (seeds[k - 1].0 + 1, seeds[k - 1].1 + 1) {
            k += 1;
        }
        let (a, b) = (seeds[k - 1].0 + 8, seeds[k - 1].1 + 8);
        let start = q as i32 - p as i32;
        if a - p >= t.len() - 1 {
            return Some((start, b + t.len() - a));
        }
        if p == 0 {
            let tail = &t[a..];
            let n = tail.len();
            if s.get(b + 1..b + n) == Some(&tail[1..]) {
                return Some((start, b + n));
            }
            if s.get(b..b + n - 1) == Some(&tail[1..]) {
                return Some((start, b + n - 1));
            }
            if s.get(b + 1..b + n + 1) == Some(tail) {
                return Some((start, b + n + 1));
            }
        } else if a == t.len() {
            let same = |delta: i32, len: usize| {
                let x = start + delta;
                // V2 permits a seed at the leading boundary to wrap to the read tail.
                let x = if x < 0 { x + s.len() as i32 } else { x };
                x >= 0 && s.get(x as usize..x as usize + len) == Some(&t[..len])
            };
            if same(0, p - 1) {
                return Some((start, b));
            }
            if same(1, p - 1) {
                return Some((start + 1, b));
            }
            if same(-1, p) {
                return Some((start - 1, b));
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clipped_boundary_and_single_edits() {
        let t = b"ACGTACGTACGTACGTA";
        assert_eq!(
            align(t, b"ACGTACGTTCGTACGTA", &[(0, 0), (9, 9)]),
            Some((0, 17))
        );
        assert_eq!(
            align(t, b"ACGTACGTCGTACGTA", &[(0, 0), (9, 8)]),
            Some((0, 16))
        );
        assert_eq!(
            align(t, b"ACGTACGTTACGTACGTA", &[(0, 0), (8, 9)]),
            Some((0, 18))
        );
        assert_eq!(
            align(
                t,
                b"ATACGTACGTACGTAC",
                &[(3, 1), (4, 2), (5, 3), (6, 4), (7, 5), (8, 6), (9, 7)]
            ),
            Some((-2, 15))
        );
    }

    #[test]
    fn shortest_linker_layout() {
        let s = format!(
            "{}TACGT{}CGACTC{}",
            "A".repeat(17),
            "C".repeat(18),
            "G".repeat(33)
        );
        assert_eq!(linkers(s.as_bytes()), Some((17, 40)));
        assert_eq!(linkers(&s.as_bytes()[1..]), None);
    }
}
