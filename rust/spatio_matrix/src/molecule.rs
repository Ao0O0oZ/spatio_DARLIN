//! Keep compact read assignments until spatial barcode and UMI corrections are
//! known. R2 is then scanned once, without a text index or a temporary FASTQ.
use super::*;
use crate::barcode::{name, unpad, Decoder, Spot, Umi};
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use std::{
    collections::{BTreeMap, HashMap},
    hash::{DefaultHasher, Hash, Hasher},
    io::{BufRead, BufReader},
};

#[derive(Default)]
struct Record {
    fields: [Vec<u8>; 4],
}
impl Record {
    fn read(&mut self, f: &mut impl BufRead) -> Result<bool> {
        for (i, line) in self.fields.iter_mut().enumerate() {
            line.clear();
            if f.read_until(b'\n', line)? == 0 {
                ensure!(i == 0, "truncated FASTQ record");
                return Ok(false);
            }
            while matches!(line.last(), Some(b'\r' | b'\n')) {
                line.pop();
            }
        }
        let [h, s, p, q] = &self.fields;
        ensure!(
            h.starts_with(b"@") && p.starts_with(b"+") && s.len() == q.len(),
            "invalid FASTQ record"
        );
        Ok(true)
    }
    fn id(&self) -> u64 {
        let id = self.fields[0]
            .split(|b| b.is_ascii_whitespace())
            .next()
            .unwrap();
        let mut hash = DefaultHasher::new();
        id.strip_suffix(b"/1")
            .or_else(|| id.strip_suffix(b"/2"))
            .unwrap_or(id)
            .hash(&mut hash);
        hash.finish()
    }
}
type Frequencies = HashMap<Umi, usize>;
type Locations = HashMap<Spot, Frequencies>;

fn merge_types(counts: &mut Locations) -> HashMap<Spot, Spot> {
    // Collapse a singleton UMI variant only into a well-supported A/B type.
    let mut best = HashMap::<Spot, (Spot, usize)>::new();
    for (&s, v) in counts.iter() {
        if v.len() < 10 {
            continue;
        }
        let entry = best.entry(s.map(|n| n % 384)).or_insert((s, v.len()));
        if v.len() > entry.1 || (v.len() == entry.1 && name(s) < name(entry.0)) {
            *entry = (s, v.len());
        }
    }
    let mut redirects = HashMap::new();
    for (&s, v) in counts.iter() {
        if v.len() == 1 {
            if let Some(&(target, _)) = best.get(&s.map(|n| n % 384)) {
                redirects.insert(s, target);
            }
        }
    }
    for (&s, &target) in &redirects {
        let (u, n) = counts.remove(&s).unwrap().into_iter().next().unwrap();
        *counts.get_mut(&target).unwrap().entry(u).or_default() += n;
    }
    redirects
}
fn correct(freq: &Frequencies) -> HashMap<Umi, Umi> {
    let mut ranked: Vec<_> = freq
        .iter()
        .map(|(&u, &n)| (std::cmp::Reverse(n), u))
        .collect();
    ranked.sort_unstable();
    let mut prefixes = HashMap::<[u8; 6], Umi>::new();
    let mut suffixes = HashMap::<[u8; 6], Umi>::new();
    let mut edits = HashMap::new();
    for (_, u) in ranked {
        let a: [u8; 6] = u[..6].try_into().unwrap();
        let b: [u8; 6] = u[6..].try_into().unwrap();
        // V2 gives the prefix match precedence. Only a UMI with two unused
        // halves becomes a new correction anchor.
        if let Some(&anchor) = prefixes.get(&a).or_else(|| suffixes.get(&b)) {
            if u.iter().zip(anchor).filter(|(x, y)| **x != *y).count() == 1 {
                edits.insert(u, anchor);
            }
        } else {
            prefixes.insert(a, u);
            suffixes.insert(b, u);
        }
    }
    edits
}

pub fn count(
    r1: &Path,
    r2: &Path,
    reference: &Path,
    out: &Path,
    audit: bool,
) -> Result<(usize, usize)> {
    let decoder = Decoder::load(reference)?;
    let mut reads = Vec::new();
    let mut counts = Locations::new();
    let mut fq = BufReader::new(MultiGzDecoder::new(File::open(r1)?));
    let mut batch: Vec<_> = (0..32768).map(|_| Record::default()).collect();
    let mut audit_file = if audit {
        Some(BufWriter::new(File::create(out.join("assigned.tsv"))?))
    } else {
        None
    };
    loop {
        let mut size = 0;
        for r in &mut batch {
            if !r.read(&mut fq)? {
                break;
            }
            size += 1;
        }
        if size == 0 {
            break;
        }
        let decoded: Vec<_> = batch[..size]
            .par_iter()
            .map(|r| (r.id(), decoder.decode(&r.fields[1])))
            .collect();
        for (hash, call) in decoded {
            if let Some((s, u)) = call {
                *counts.entry(s).or_default().entry(u).or_default() += 1;
                if let Some(w) = &mut audit_file {
                    writeln!(
                        w,
                        "{}\t{}\t{}",
                        reads.len(),
                        name(s),
                        std::str::from_utf8(unpad(&u))?
                    )?;
                }
            }
            reads.push((hash, call));
        }
    }
    if let Some(w) = &mut audit_file {
        w.flush()?;
    }
    let redirects = merge_types(&mut counts);
    let mut sorted: Vec<_> = counts.into_iter().collect();
    sorted.sort_unstable_by_key(|v| v.0);
    let mut stats = BufWriter::new(File::create(out.join("spatial.tsv"))?);
    writeln!(stats, "#Type\tReadsNum\tUMI")?;
    let mut lookup = HashMap::new();
    let mut groups = Vec::new();
    for (spot, freq) in sorted {
        let edits = correct(&freq);
        writeln!(
            stats,
            "{}\t{}\t{}",
            name(spot),
            freq.values().sum::<usize>(),
            freq.len() - edits.len()
        )?;
        let mut umis: Vec<_> = freq.keys().copied().collect();
        umis.sort_unstable();
        for &u in &umis {
            if !edits.contains_key(&u) {
                lookup.insert((spot, u), groups.len());
                groups.push((spot, u, HashMap::<Vec<u8>, usize>::new()));
            }
        }
        for (u, parent) in edits {
            lookup.insert((spot, u), lookup[&(spot, parent)]);
        }
    }
    stats.flush()?;
    let mut lengths = BTreeMap::<usize, usize>::new();
    let mut fq = BufReader::new(MultiGzDecoder::new(File::open(r2)?));
    let mut r = Record::default();
    for (i, &(id, call)) in reads.iter().enumerate() {
        ensure!(
            r.read(&mut fq)? && r.id() == id,
            "mismatched FASTQ pair at read {}",
            i + 1
        );
        let s = &r.fields[1];
        *lengths.entry(s.len()).or_default() += 1;
        if let Some((spot, u)) = call {
            let spot = redirects.get(&spot).copied().unwrap_or(spot);
            let counts = &mut groups[lookup[&(spot, u)]].2;
            if let Some(n) = counts.get_mut(s) {
                *n += 1;
            } else {
                counts.insert(s.clone(), 1);
            }
        }
    }
    ensure!(!r.read(&mut fq)?, "extra reads in R2");
    let mut hist = BufWriter::new(File::create(out.join("lengths.tsv"))?);
    writeln!(hist, "length\treads")?;
    for (length, n) in lengths {
        writeln!(hist, "{length}\t{n}")?;
    }
    hist.flush()?;
    let mut total = 0;
    gz(&out.join("molecules.tsv.gz"), |w| {
        writeln!(w, "spot\tumi\tbarcode\treads")?;
        for (spot, u, counts) in groups {
            let tag = name(spot);
            let umi = std::str::from_utf8(unpad(&u))?;
            let mut items: Vec<_> = counts.into_iter().collect();
            items.sort_unstable();
            for (s, n) in items {
                write!(w, "{tag}\t{umi}\t")?;
                w.write_all(&s)?;
                writeln!(w, "\t{n}")?;
                total += 1;
            }
        }
        Ok(())
    })?;
    Ok((reads.len(), total))
}

#[test]
fn umi_support_and_tie_break() {
    let a = *b"ACGTACGTACGT";
    let b = *b"ACGTACGTACGA";
    let c = *b"ACTTACGTACGA";
    let f = HashMap::from([(a, 10), (b, 10), (c, 1)]);
    assert_eq!(correct(&f), HashMap::from([(a, b), (c, b)]));
}

#[test]
fn singleton_types_need_ten_distinct_umis() {
    let mut counts = Locations::new();
    let source = [384, 2, 3];
    let target = [0, 2, 3];
    counts.insert(source, HashMap::from([(*b"ACGTACGTACGT", 15)]));
    counts.insert(target, (1..10).map(|i| ([i; 12], 1)).collect());
    assert!(merge_types(&mut counts).is_empty());
    counts.get_mut(&target).unwrap().insert([10; 12], 1);
    assert_eq!(merge_types(&mut counts)[&source], target);
    assert_eq!(counts[&target].values().sum::<usize>(), 25);
}
