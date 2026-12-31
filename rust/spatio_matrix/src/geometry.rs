//! Level 1 numbering includes the gap row/column between adjacent blocks.
use super::*;
use std::sync::OnceLock;
pub const ROWS: usize = 51;
pub const COLS: usize = 45;
pub const NX: usize = 42;
pub const NY: usize = 43;
pub const N: usize = NX * NY * ROWS * COLS;
const WIDTH: usize = NX * (COLS + 1) - 1;
const HEIGHT: usize = NY * (ROWS + 1) - 1;
pub const SIZE: usize = WIDTH * HEIGHT;

pub fn coords(i: usize) -> [usize; 4] {
    let block = i / (ROWS * COLS);
    [block / NX, block % NX, i / COLS % ROWS, i % COLS]
}
struct Grid {
    ids: Vec<u32>,
    order: Vec<(i32, i32)>,
}
fn grid() -> &'static Grid {
    static GRID: OnceLock<Grid> = OnceLock::new();
    GRID.get_or_init(|| {
        // Breadth-first traversal, clockwise from the upper left neighbour.
        let mut ids = vec![u32::MAX; SIZE];
        let mut order = Vec::with_capacity(SIZE);
        order.push((0i32, 0i32));
        ids[0] = 0;
        for i in 0..SIZE {
            let (r, c) = order[i];
            let left = c - (r & 1);
            for (y, x) in [
                (r - 1, left),
                (r - 1, left + 1),
                (r, c + 1),
                (r + 1, left + 1),
                (r + 1, left),
                (r, c - 1),
            ] {
                if y as usize >= HEIGHT || x as usize >= WIDTH {
                    continue;
                }
                let id = &mut ids[y as usize * WIDTH + x as usize];
                if *id == u32::MAX {
                    *id = order.len() as u32;
                    order.push((y, x));
                }
            }
        }
        Grid { ids, order }
    })
}
pub fn level_id([by, bx, y, x]: [usize; 4]) -> Result<u32> {
    ensure!(
        by < NY && bx < NX && y < ROWS && x < COLS,
        "invalid chip coordinates {by},{bx},{y},{x}"
    );
    Ok(grid().ids[(by * (ROWS + 1) + y) * WIDTH + bx * (COLS + 1) + x])
}
pub fn export(dir: &Path) -> Result<()> {
    let dx = 1000.0 / NX as f64 / (COLS + 1) as f64;
    let dy = dx * 3f64.sqrt() / 2.;
    gz(&dir.join("barcodes.tsv.gz"), |w| {
        for i in 0..SIZE {
            writeln!(w, "L1_{i}")?;
        }
        Ok(())
    })?;
    gz(&dir.join("barcodes_pos.tsv.gz"), |w| {
        for (i, &(y, x)) in grid().order.iter().enumerate() {
            writeln!(
                w,
                "L1_{i}\t{}\t{}",
                (x as f64 + 1. - 0.5 * (y & 1) as f64) * dx,
                (y + 1) as f64 * dy
            )?;
        }
        Ok(())
    })
}
#[test]
fn known_spots() {
    assert_eq!(level_id([0, 0, 2, 22]).unwrap(), 410);
    assert_eq!(level_id([0, 0, 6, 29]).unwrap(), 790);
    assert_eq!(SIZE, 4315785);
    assert!(level_id([0, 0, 51, 0]).is_err());
}
