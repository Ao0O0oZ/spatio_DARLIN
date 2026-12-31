//! Count one per filtered molecule. Cell membership is a many-to-many relation.
use super::*;
use crate::geometry::{level_id, SIZE};
use std::{
    collections::HashMap,
    fs,
    io::{BufRead, BufReader},
};
type Counts = HashMap<(u32, u32), u64>;

fn write_counts(dir: &Path, features: &str, cols: usize, counts: &Counts) -> Result<()> {
    fs::create_dir_all(dir)?;
    gz(&dir.join("features.tsv.gz"), |w| {
        Ok(w.write_all(features.as_bytes())?)
    })?;
    let mut entries: Vec<_> = counts.iter().collect();
    entries.sort_unstable_by_key(|&(&(row, col), _)| (col, row));
    gz(&dir.join("matrix.mtx.gz"), |w| {
        writeln!(
            w,
            "%%MatrixMarket matrix coordinate integer general\n%\n{}\t{cols}\t{}",
            features.lines().count(),
            counts.len()
        )?;
        for (&(row, col), value) in entries {
            writeln!(w, "{}\t{}\t{value}", row + 1, col + 1)?;
        }
        Ok(())
    })
}

fn aggregate(spots: &Counts, map: &Path) -> Result<(Vec<String>, Counts)> {
    // Materialize only the occupied spots, but enumerate ALL cells in file order.
    let mut occupied = HashMap::<u32, Vec<(u32, u64)>>::new();
    for (&(row, col), &v) in spots {
        occupied.entry(col).or_default().push((row, v));
    }
    let mut counts = Counts::new();
    let mut ids = HashMap::<String, u32>::new();
    let mut names = Vec::new();
    let mut file = BufReader::new(File::open(map)?);
    let mut line = String::new();
    while file.read_line(&mut line)? > 0 {
        let (id, cell) = parse_membership(&line)?;
        let col = if let Some(&col) = ids.get(cell) {
            col
        } else {
            let col = names.len() as u32;
            names.push(cell.to_owned());
            ids.insert(cell.to_owned(), col);
            col
        };
        if let Some(values) = occupied.get(&id) {
            for &(row, value) in values {
                *counts.entry((row, col)).or_default() += value;
            }
        }
        line.clear();
    }
    ensure!(!names.is_empty(), "empty segmentation");
    Ok((names, counts))
}

fn parse_membership(line: &str) -> Result<(u32, &str)> {
    let (spot, cell) = line
        .trim_end()
        .split_once('\t')
        .ok_or_else(|| anyhow::anyhow!("expected spot and cell"))?;
    let id: u32 = spot
        .strip_prefix("L1_")
        .ok_or_else(|| anyhow::anyhow!("invalid Level 1 spot {spot}"))?
        .parse()?;
    ensure!(
        (id as usize) < SIZE && !cell.is_empty() && !cell.contains('\t'),
        "invalid segmentation row {line}"
    );
    Ok((id, cell))
}

pub fn check_segmentation(map: &Path, limit: usize) -> Result<()> {
    let mut count = 0;
    for line in BufReader::new(File::open(map)?).lines().take(limit) {
        parse_membership(&line?)?;
        count += 1;
    }
    ensure!(count > 0, "empty segmentation");
    Ok(())
}

pub fn build(
    molecules: &Path,
    features: &Path,
    positions: &Path,
    output: &Path,
    segmentation: Option<&Path>,
) -> Result<(usize, usize, usize, usize)> {
    let text = fs::read_to_string(features)?;
    let mut rows = HashMap::new();
    for (i, line) in text.lines().enumerate() {
        let name = line.split('\t').next().unwrap_or_default();
        ensure!(
            !name.is_empty() && rows.insert(name, i as u32).is_none(),
            "invalid or repeated LB"
        );
    }
    let positions = fs::read_to_string(positions)?;
    let mut ids = HashMap::new();
    for line in positions.lines() {
        let mut parts = line.split('\t');
        let name = parts.next().unwrap_or_default();
        let mut coords = [0; 4];
        for c in &mut coords {
            *c = parts.next().unwrap_or_default().parse()?;
        }
        ensure!(
            parts.next().is_none() && ids.insert(name, level_id(coords)?).is_none(),
            "bad mapping for {name}"
        );
    }
    let mut spots = Counts::new();
    let mut unmapped = 0;
    for line in fs::read_to_string(molecules)?.lines() {
        let mut fields = line.split('\t');
        let bc = fields.next().unwrap_or_default();
        let umi = fields.next().unwrap_or_default();
        let lb = fields.next().unwrap_or_default();
        let reads: u64 = fields.next().unwrap_or_default().parse()?;
        ensure!(
            !bc.is_empty() && !umi.is_empty() && reads > 0 && fields.next().is_none(),
            "invalid molecule"
        );
        let row = *rows
            .get(lb)
            .ok_or_else(|| anyhow::anyhow!("missing LB in features"))?;
        if let Some(&col) = ids.get(bc) {
            *spots.entry((row, col)).or_default() += 1;
        } else {
            unmapped += 1;
        }
    }
    write_counts(&output.join("level_1"), &text, SIZE, &spots)?;
    let mut ncells = 0;
    let mut nnz = 0;
    if let Some(map) = segmentation {
        let dir = output.join("cellbin");
        let (names, counts) = aggregate(&spots, map)?;
        ncells = names.len();
        nnz = counts.len();
        write_counts(&dir, &text, ncells, &counts)?;
        gz(&dir.join("barcodes.tsv.gz"), |w| {
            for name in names {
                writeln!(w, "{name}")?;
            }
            Ok(())
        })?;
    }
    Ok((spots.len(), unmapped, ncells, nnz))
}
