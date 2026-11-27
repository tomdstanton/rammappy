use pyo3::exceptions::{PyException, PyKeyError, PyOSError, PyRuntimeError, PyValueError};
use pyo3::ffi;
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyTuple, PyType};
use std::ffi::CStr;
use std::ptr;

pyo3::create_exception!(
    rammappy._rammappy,
    RammappyError,
    PyException,
    "Base exception for all rammappy errors."
);

static FORMAT_ERROR: PyOnceLock<Py<PyType>> = PyOnceLock::new();
static SEQUENCE_NOT_FOUND_ERROR: PyOnceLock<Py<PyType>> = PyOnceLock::new();
static INDEX_IO_ERROR: PyOnceLock<Py<PyType>> = PyOnceLock::new();
static ALIGNMENT_ERROR: PyOnceLock<Py<PyType>> = PyOnceLock::new();

fn create_dual_exception<'py>(
    py: Python<'py>,
    qualname: &'static CStr,
    doc: &'static CStr,
    stdlib_base: Bound<'py, PyType>,
) -> PyResult<Py<PyType>> {
    let domain_base = py.get_type::<RammappyError>();
    let bases = PyTuple::new(py, [domain_base.as_any(), stdlib_base.as_any()])?;
    let raw = unsafe {
        ffi::PyErr_NewExceptionWithDoc(
            qualname.as_ptr(),
            doc.as_ptr(),
            bases.as_ptr(),
            ptr::null_mut(),
        )
    };
    let obj = unsafe { Bound::from_owned_ptr_or_err(py, raw)? };
    Ok(obj.cast_into::<PyType>()?.unbind())
}

pub fn format_error_type(py: Python<'_>) -> PyResult<&Bound<'_, PyType>> {
    FORMAT_ERROR
        .get_or_try_init(py, || {
            create_dual_exception(
                py,
                c"rammappy._rammappy.FormatError",
                c"Malformed sequence, FASTA/FASTQ, junction file, or parameter value.",
                py.get_type::<PyValueError>(),
            )
        })
        .map(|ty| ty.bind(py))
}

pub fn sequence_not_found_error_type(py: Python<'_>) -> PyResult<&Bound<'_, PyType>> {
    SEQUENCE_NOT_FOUND_ERROR
        .get_or_try_init(py, || {
            create_dual_exception(
                py,
                c"rammappy._rammappy.SequenceNotFoundError",
                c"Requested target sequence name or index was not found in the Index.",
                py.get_type::<PyKeyError>(),
            )
        })
        .map(|ty| ty.bind(py))
}

pub fn index_io_error_type(py: Python<'_>) -> PyResult<&Bound<'_, PyType>> {
    INDEX_IO_ERROR
        .get_or_try_init(py, || {
            create_dual_exception(
                py,
                c"rammappy._rammappy.IndexIOError",
                c"I/O failure while reading or writing an index, FASTX, or junction file.",
                py.get_type::<PyOSError>(),
            )
        })
        .map(|ty| ty.bind(py))
}

pub fn alignment_error_type(py: Python<'_>) -> PyResult<&Bound<'_, PyType>> {
    ALIGNMENT_ERROR
        .get_or_try_init(py, || {
            create_dual_exception(
                py,
                c"rammappy._rammappy.AlignmentError",
                c"Runtime error in the alignment engine or worker thread pool.",
                py.get_type::<PyRuntimeError>(),
            )
        })
        .map(|ty| ty.bind(py))
}

pub fn format_err(msg: impl Into<String>) -> PyErr {
    let msg = msg.into();
    Python::attach(|py| match format_error_type(py) {
        Ok(ty) => PyErr::from_type(ty.clone(), (msg,)),
        Err(e) => e,
    })
}

pub fn seq_not_found_err(msg: impl Into<String>) -> PyErr {
    let msg = msg.into();
    Python::attach(|py| match sequence_not_found_error_type(py) {
        Ok(ty) => PyErr::from_type(ty.clone(), (msg,)),
        Err(e) => e,
    })
}

pub fn index_io_err(msg: impl Into<String>) -> PyErr {
    let msg = msg.into();
    Python::attach(|py| match index_io_error_type(py) {
        Ok(ty) => PyErr::from_type(ty.clone(), (msg,)),
        Err(e) => e,
    })
}

pub fn alignment_err(msg: impl Into<String>) -> PyErr {
    let msg = msg.into();
    Python::attach(|py| match alignment_error_type(py) {
        Ok(ty) => PyErr::from_type(ty.clone(), (msg,)),
        Err(e) => e,
    })
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = m.py();
    m.add("RammappyError", py.get_type::<RammappyError>())?;
    m.add("FormatError", format_error_type(py)?)?;
    m.add("SequenceNotFoundError", sequence_not_found_error_type(py)?)?;
    m.add("IndexIOError", index_io_error_type(py)?)?;
    m.add("AlignmentError", alignment_error_type(py)?)?;
    Ok(())
}
