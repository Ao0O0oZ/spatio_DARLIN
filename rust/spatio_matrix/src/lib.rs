//! S3000 V2 kernels. All expensive work runs outside the Python GIL.
mod barcode;
mod chip;
mod geometry;
mod matrix;
mod molecule;
use anyhow::{ensure, Result};
use flate2::{write::GzEncoder, Compression};
use pyo3::prelude::*;
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
};

fn gz(path: &Path, f: impl FnOnce(&mut dyn Write) -> Result<()>) -> Result<()> {
    let mut writer = BufWriter::new(GzEncoder::new(
        BufWriter::new(File::create(path)?),
        Compression::fast(),
    ));
    f(&mut writer)?;
    writer.into_inner()?.finish()?.flush()?;
    Ok(())
}
fn run<T: Send>(py: Python<'_>, job: impl FnOnce() -> Result<T> + Send) -> PyResult<T> {
    py.allow_threads(job)
        .map_err(|e| pyo3::exceptions::PyValueError::new_err(format!("{e:#}")))
}

#[pyfunction]
fn geometry_files(py: Python<'_>, directory: PathBuf) -> PyResult<()> {
    run(py, || geometry::export(&directory))
}

#[pyfunction]
#[pyo3(signature=(molecules,features,positions,output,segmentation=None))]
fn matrices(
    py: Python<'_>,
    molecules: PathBuf,
    features: PathBuf,
    positions: PathBuf,
    output: PathBuf,
    segmentation: Option<PathBuf>,
) -> PyResult<(usize, usize, usize, usize)> {
    run(py, || {
        matrix::build(
            &molecules,
            &features,
            &positions,
            &output,
            segmentation.as_deref(),
        )
    })
}

#[pymodule]
fn _spatio_matrix(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(check_decoder, module)?)?;
    module.add_function(wrap_pyfunction!(check_index, module)?)?;
    module.add_function(wrap_pyfunction!(check_chip, module)?)?;
    module.add_function(wrap_pyfunction!(check_segmentation, module)?)?;
    module.add_function(wrap_pyfunction!(count_reads, module)?)?;
    module.add_function(wrap_pyfunction!(locate, module)?)?;
    module.add_function(wrap_pyfunction!(geometry_files, module)?)?;
    module.add_function(wrap_pyfunction!(matrices, module)?)?;
    Ok(())
}

#[pyfunction]
fn check_decoder(py: Python<'_>, directory: PathBuf) -> PyResult<()> {
    run(py, || barcode::Decoder::load(&directory).map(drop))
}

#[pyfunction]
fn check_index(py: Python<'_>, path: PathBuf) -> PyResult<()> {
    run(py, || chip::check_index(&path))
}

#[pyfunction]
fn check_chip(py: Python<'_>, path: PathBuf, limit: usize) -> PyResult<()> {
    run(py, || chip::check_chip(&path, limit))
}

#[pyfunction]
fn check_segmentation(py: Python<'_>, path: PathBuf, limit: usize) -> PyResult<()> {
    run(py, || matrix::check_segmentation(&path, limit))
}

#[pyfunction]
fn locate(
    py: Python<'_>,
    chip_file: PathBuf,
    reference: PathBuf,
    stats: PathBuf,
    output: PathBuf,
) -> PyResult<usize> {
    run(py, || chip::locate(&chip_file, &reference, &stats, &output))
}
#[pyfunction]
#[pyo3(signature=(r1,r2,reference,output,threads,audit=false))]
fn count_reads(
    py: Python<'_>,
    r1: PathBuf,
    r2: PathBuf,
    reference: PathBuf,
    output: PathBuf,
    threads: usize,
    audit: bool,
) -> PyResult<(usize, usize)> {
    run(py, || {
        ensure!(threads > 0, "threads must be positive");
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?;
        pool.install(|| molecule::count(&r1, &r2, &reference, &output, audit))
    })
}
