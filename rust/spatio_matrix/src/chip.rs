//! S3000 V2 optical decoding. Physical indices are block-major, without gaps.
use super::*;
use crate::geometry::*;
use std::{collections::HashMap, fs};
type Code = [usize; 3];
const WIDTH: usize = COLS * NX;
const HEIGHT: usize = ROWS * NY;
fn index(y: usize, x: usize) -> usize {
    ((y / ROWS) * NX + x / COLS) * ROWS * COLS + (y % ROWS) * COLS + x % COLS
}

#[derive(Default)]
struct Optical {
    exact: usize,
    near: Vec<usize>,
    // V2 assigns each ambiguous six-cycle signal to the first segment
    // that requested candidates. Changing this changes the admissible triples.
    owner: Option<usize>,
}
fn reference(path: &Path) -> Result<Vec<Optical>> {
    let mut table: Vec<_> = (0..4096).map(|_| Optical::default()).collect();
    let mut seen = [false; 385];
    for line in fs::read_to_string(path)?.lines().skip(1) {
        let fields: Vec<_> = line.split_whitespace().collect();
        ensure!(fields.len() == 14, "bad optical index row");
        let id = fields[0].parse::<usize>()?;
        ensure!(id > 0 && id <= 384, "invalid V2 index");
        ensure!(!seen[id], "duplicate V2 index {id}");
        seen[id] = true;
        let mut code = 0;
        for j in 2..8 {
            let v = match (fields[j], fields[j + 6]) {
                ("1", "0") => 0,
                ("0", "1") => 1,
                ("0", "0") => 2,
                _ => anyhow::bail!("invalid optical channels"),
            };
            code = (code << 2) | v;
        }
        ensure!(table[code].exact == 0, "duplicate optical signal");
        table[code].exact = id;
        for shift in (0..12).step_by(2) {
            let v = (code >> shift) & 3;
            for alt in 0..=3 {
                if v != alt && !(alt == 3 && v == 2) {
                    table[code ^ ((v ^ alt) << shift)].near.push(id);
                }
            }
        }
    }
    ensure!(
        table.iter().filter(|r| r.exact != 0).count() == 384,
        "incomplete V2 optical reference"
    );
    Ok(table)
}

pub fn check_index(path: &Path) -> Result<()> {
    reference(path).map(drop)
}

fn check_signal(line: &str, spot: usize) -> Result<()> {
    ensure!(
        line.len() == 18 && line.bytes().all(|b| matches!(b, b'0'..=b'3')),
        "invalid HE.txt at spot {spot}"
    );
    Ok(())
}

/// Preview the first signals without unpacking the slide.
pub fn check_chip(path: &Path, limit: usize) -> Result<()> {
    use std::io::{BufRead, BufReader, Read};
    let file = File::open(path)?;
    let input: Box<dyn Read> = if path.extension().is_some_and(|e| e == "gz") {
        Box::new(flate2::read::MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let mut reader = BufReader::new(input);
    let mut buffer = String::new();
    let mut count = 0;
    while count < limit && reader.read_line(&mut buffer)? > 0 {
        let line = buffer.trim();
        if !line.is_empty() && !line.starts_with('#') {
            check_signal(line, count)?;
            count += 1;
        }
        buffer.clear();
    }
    ensure!(count > 0, "empty HE.txt");
    Ok(())
}

#[derive(Default)]
struct Group {
    raw: Vec<usize>,
    hits: usize,
    exact: bool,
}
struct Library {
    names: Vec<String>,
    umi: Vec<u32>,
    groups: Vec<Group>,
    by_code: HashMap<Code, usize>,
    prefixes: Vec<bool>,
}
impl Library {
    fn load(path: &Path) -> Result<Self> {
        let mut lib = Self {
            names: vec![String::new()],
            umi: vec![0],
            groups: vec![],
            by_code: HashMap::new(),
            prefixes: vec![false; 385 * 385],
        };
        for line in fs::read_to_string(path)?
            .lines()
            .filter(|s| !s.starts_with('#'))
        {
            let mut fields = line.split_whitespace();
            let name = fields.next().unwrap_or_default();
            let mut pieces = name.split('-');
            let mut code = [0; 3];
            for (j, c) in code.iter_mut().enumerate() {
                let piece = pieces.next().unwrap_or_default();
                ensure!(
                    piece.starts_with("V2A") || piece.starts_with("V2B"),
                    "expected V2 barcode"
                );
                let (prefix, v) = piece
                    .split_once('_')
                    .ok_or_else(|| anyhow::anyhow!("invalid V2 barcode"))?;
                *c = v.parse()?;
                ensure!(
                    (1..=384).contains(c) && prefix[3..] == format!("bc{}", j + 1),
                    "invalid V2 segment"
                );
            }
            let n: u32 = fields.nth(1).unwrap_or_default().parse()?;
            ensure!(
                n > 0 && pieces.next().is_none(),
                "invalid spatial statistics"
            );
            let id = lib.names.len();
            lib.names.push(name.to_string());
            lib.umi.push(n);
            lib.prefixes[code[0] * 385 + code[1]] = true;
            let group = lib.by_code.entry(code).or_insert_with(|| {
                lib.groups.push(Group::default());
                lib.groups.len() - 1
            });
            lib.groups[*group].raw.push(id);
        }
        Ok(lib)
    }
}

// Upper Tukey fence for horizontal UMI changes. Ignore transitions across long gaps.
fn fence(dists: &[Option<u32>]) -> Option<f64> {
    let mut skipped = 0;
    let mut valid = Vec::new();
    for d in dists {
        if let Some(v) = d {
            if skipped < 3 {
                valid.push(*v)
            }
            skipped = 0;
        } else {
            skipped += 1;
        }
    }
    let n = valid.len();
    if n < 5 {
        return None;
    }
    valid.sort_unstable();
    let q3 = valid[3 * n / 4] as f64;
    Some(q3 + 1.5 * (q3 - valid[n / 4] as f64))
}
fn outliers(assigned: &[usize], lib: &Library) -> Vec<usize> {
    let mut result = Vec::new();
    for y in 0..HEIGHT {
        let mut prev = None;
        let mut dists = vec![None; WIDTH];
        for (x, d) in dists.iter_mut().enumerate() {
            let v = lib.umi[assigned[index(y, x)]];
            if v != 0 {
                *d = prev.map(|p| v.abs_diff(p));
                prev = Some(v);
            }
        }
        let mut flags = vec![false; WIDTH];
        for start in (0..WIDTH).step_by(COLS / 2) {
            let window = &dists[start..WIDTH.min(start + COLS)];
            if let Some(bound) = fence(window) {
                for (j, d) in window.iter().enumerate() {
                    if d.is_some_and(|v| v as f64 > bound.max(10.)) {
                        flags[start + j] = true;
                    }
                }
            }
        }
        for x in 0..WIDTH - 1 {
            if flags[x] && flags[x + 1] {
                result.push(index(y, x));
            }
        }
    }
    result
}

struct Neighbours {
    mean: f64,
    sd: f64,
    median: u32,
    left: u32,
    right: u32,
    limit: Option<f64>,
}
impl Neighbours {
    fn around(i: usize, assigned: &[usize], lib: &Library) -> Self {
        let [by, bx, row, col] = coords(i);
        let y = (by * ROWS + row) as isize;
        let x = (bx * COLS + col) as isize;
        let (mut left, mut right) = (0, 0);
        let mut values = Vec::new();
        let mut dists = Vec::new();
        for dy in -3..=3 {
            let mut prev = None;
            for dx in -3..=3 {
                let (r, c) = ((y + dy) as usize, (x + dx) as usize);
                let v = if r < HEIGHT && c < WIDTH {
                    lib.umi[assigned[index(r, c)]]
                } else {
                    0
                };
                // The V2 local window stops at block-local column 7.
                if col as isize + dx < 7 {
                    dists.push(if v == 0 {
                        None
                    } else {
                        prev.map(|p| v.abs_diff(p))
                    });
                }
                if v > 0 {
                    prev = Some(v);
                    values.push(v);
                    if dy == 0 && dx < 0 {
                        left = v;
                    }
                    if dy == 0 && dx > 0 && right == 0 {
                        right = v;
                    }
                }
            }
            dists.extend((col..3).map(|_| None));
        }
        values.sort_unstable_by(|a, b| b.cmp(a));
        let n = values.len();
        let mean = values.iter().map(|&v| v as f64).sum::<f64>() / n.max(1) as f64;
        let sd = (values
            .iter()
            .map(|&v| (v as f64 - mean).powi(2))
            .sum::<f64>()
            / (n.max(2) - 1) as f64)
            .sqrt();
        Self {
            mean,
            sd,
            median: values.get(n / 2).copied().unwrap_or(0),
            left,
            right,
            limit: fence(&dists),
        }
    }
    fn accepts(&self, n: u32) -> bool {
        match self.limit {
            None => self.mean > 0. && (n as f64 - self.mean).abs() <= 1.5 * self.sd,
            Some(t) if self.left == 0 && self.right == 0 => n.abs_diff(self.median) as f64 <= t,
            Some(t) => n.abs_diff(self.left).max(n.abs_diff(self.right)) as f64 <= t,
        }
    }
}

fn candidates(
    code: Code,
    skip: Option<usize>,
    refdata: &mut [Optical],
    lib: &Library,
) -> Vec<usize> {
    // Exact components first. Expand one-cycle neighbours only if necessary.
    let mut lists: [Vec<(usize, usize)>; 3] = Default::default();
    for (j, k) in code.into_iter().enumerate() {
        let v = &mut refdata[k];
        if v.exact > 0 {
            lists[j].push((v.exact, 0));
        } else {
            if *v.owner.get_or_insert(j) == j {
                lists[j].extend(v.near.iter().map(|&n| (n, 1)));
            }
            if v.near.is_empty() {
                return vec![];
            }
        }
    }
    let mut best = 4;
    let mut hits = Vec::new();
    for expand in [false, true] {
        if expand {
            for (j, k) in code.into_iter().enumerate() {
                let v = &mut refdata[k];
                let owner = *v.owner.get_or_insert(j);
                if v.exact > 0 && owner == j {
                    lists[j].extend(v.near.iter().map(|&n| (n, 1)));
                }
                // In the legacy loose pass, costs are keyed by the labelled segment.
                // A later signal can reintroduce an earlier exact key as a neighbour.
                if owner < j {
                    if let Some((tag, cost)) = lists[owner].first_mut() {
                        if *cost == 0 && v.near.contains(tag) {
                            *cost = 1;
                        }
                    }
                }
            }
        }
        for &(a, da) in &lists[0] {
            for &(b, db) in &lists[1] {
                if !lib.prefixes[a * 385 + b] {
                    continue;
                }
                for &(c, dc) in &lists[2] {
                    let diff = da + db + dc;
                    if diff > best {
                        continue;
                    }
                    if let Some(&g) = lib.by_code.get(&[a, b, c]) {
                        if lib.groups[g].exact || Some(g) == skip {
                            continue;
                        }
                        if diff < best {
                            hits.clear();
                            best = diff;
                        }
                        hits.push(g);
                    }
                }
            }
        }
        if !hits.is_empty() {
            break;
        }
    }
    hits
}

type RepeatedSignals = HashMap<usize, Vec<usize>>;
fn signals(path: &Path) -> Result<(Vec<Code>, RepeatedSignals)> {
    let mut codes = Vec::with_capacity(N);
    let mut first = HashMap::with_capacity(N);
    let mut duplicates = HashMap::<usize, Vec<usize>>::new();
    for line in fs::read_to_string(path)?.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        check_signal(line, codes.len())?;
        let mut code = [0; 3];
        for (j, b) in line.bytes().enumerate() {
            code[j / 6] = 4 * code[j / 6] + (b - b'0') as usize;
        }
        let i = codes.len();
        let key = (code[0] << 24) | (code[1] << 12) | code[2];
        let origin = *first.entry(key).or_insert(i);
        if origin == i {
            codes.push(code);
        } else {
            codes.push([4096; 3]);
            duplicates
                .entry(origin)
                .or_insert_with(|| vec![origin])
                .push(i);
        }
    }
    ensure!(
        codes.len() == N,
        "expected {N} S3000 positions, found {}",
        codes.len()
    );
    Ok((codes, duplicates))
}

pub fn locate(path: &Path, reference_path: &Path, stats: &Path, dest: &Path) -> Result<usize> {
    let mut table = reference(reference_path)?;
    let mut lib = Library::load(stats)?;
    let (codes, duplicates) = signals(path)?;
    let mut assigned = vec![0; N];
    let mut unique = vec![None; N];
    for (i, &code) in codes.iter().enumerate() {
        if code[0] == 4096 {
            continue;
        }
        let exact = code.map(|k| table[k].exact);
        if let Some(&g) = lib.by_code.get(&exact) {
            unique[i] = Some(g);
            lib.groups[g].exact = true;
            if !duplicates.contains_key(&i) && lib.groups[g].raw.len() == 1 {
                assigned[i] = lib.groups[g].raw[0];
            }
        }
    }
    let mut excluded = HashMap::new();
    for i in outliers(&assigned, &lib) {
        if let Some(g) = unique[i].take() {
            excluded.insert(i, g);
            lib.groups[g].exact = false;
            assigned[i] = 0;
        }
    }
    let mut pending = Vec::new();
    for (i, code) in codes.into_iter().enumerate() {
        if code[0] == 4096 || assigned[i] != 0 {
            continue;
        }
        let hits = if let Some(g) = unique[i] {
            vec![g]
        } else {
            candidates(code, excluded.get(&i).copied(), &mut table, &lib)
        };
        if hits.is_empty() {
            continue;
        }
        for &g in &hits {
            lib.groups[g].hits += 1;
        }
        pending.push((i, hits));
    }
    let mut ambiguous = Vec::new();
    for (i, hits) in pending {
        if hits.iter().any(|&g| lib.groups[g].hits > 1) {
            continue;
        }
        let raw: Vec<_> = hits
            .iter()
            .flat_map(|&g| lib.groups[g].raw.iter().copied())
            .collect();
        if raw.len() == 1 && !duplicates.contains_key(&i) {
            assigned[i] = raw[0];
        } else {
            ambiguous.push((i, raw));
        }
    }
    // V2's final tie-break uses UMI evidence only. Leave unresolved ties unmapped.
    for (i, raw) in ambiguous {
        let positions = duplicates
            .get(&i)
            .map(Vec::as_slice)
            .unwrap_or(std::slice::from_ref(&i));
        let mut matches = Vec::new();
        let mut frequency = HashMap::<usize, usize>::new();
        for &p in positions {
            let nb = Neighbours::around(p, &assigned, &lib);
            let mut valid = Vec::new();
            for &id in &raw {
                if nb.accepts(lib.umi[id]) {
                    *frequency.entry(id).or_default() += 1;
                    valid.push(id);
                }
            }
            matches.push((p, valid));
        }
        for (p, valid) in matches {
            let mut single = valid.into_iter().filter(|id| frequency[id] == 1);
            if let (Some(id), None) = (single.next(), single.next()) {
                assigned[p] = id;
            }
        }
    }
    let mut file = BufWriter::new(File::create(dest)?);
    let mut count = 0;
    for (i, id) in assigned.into_iter().enumerate() {
        if id == 0 {
            continue;
        }
        let [by, bx, y, x] = coords(i);
        writeln!(file, "{}\t{by}\t{bx}\t{y}\t{x}", lib.names[id])?;
        count += 1;
    }
    file.flush()?;
    Ok(count)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn physical_block_order_round_trips() {
        for i in [0, COLS - 1, COLS * ROWS, NX * COLS * ROWS, N - 1] {
            let [by, bx, y, x] = coords(i);
            assert_eq!(index(by * ROWS + y, bx * COLS + x), i);
        }
    }

    #[test]
    fn loose_pass_preserves_segment_labelled_costs() {
        // The third signal has already been expanded in segment one. Its
        // neighbours include the first signal, making both triples equally good.
        let mut table = [
            Optical {
                exact: 1,
                near: vec![2],
                owner: Some(0),
            },
            Optical {
                exact: 3,
                near: vec![4],
                owner: Some(1),
            },
            Optical {
                exact: 5,
                near: vec![1],
                owner: Some(0),
            },
        ];
        let mut lib = Library {
            names: vec![],
            umi: vec![],
            groups: vec![Group::default(), Group::default()],
            by_code: HashMap::from([([1, 4, 5], 0), ([2, 4, 5], 1)]),
            prefixes: vec![true; 385 * 385],
        };
        assert_eq!(candidates([0, 1, 2], None, &mut table, &lib), vec![0, 1]);
        lib.groups[0].exact = true;
        assert_eq!(candidates([0, 1, 2], None, &mut table, &lib), vec![1]);
    }
}
