use pyo3::prelude::*;

pub mod align;
pub mod buffer;
pub mod exceptions;
pub mod fasta;
pub mod options;
pub mod sketch;

#[pymodule]
fn _rammappy(_py: Python<'_>, m: &Bound<'_, PyModule>) -> PyResult<()> {
    exceptions::register(m)?;
    buffer::register(m)?;
    fasta::register(m)?;
    options::register(m)?;
    align::register(m)?;
    sketch::register(m)?;
    Ok(())
}
