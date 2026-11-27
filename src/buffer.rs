use pyo3::exceptions::{PyBufferError, PyTypeError};
use pyo3::ffi;
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyMemoryView, PyString};
use std::ffi::{CStr, c_int, c_void};
use std::mem::MaybeUninit;
use std::ptr::NonNull;
use std::sync::Arc;

/// Pinned read-only PEP 3118 `Py_buffer` released automatically on Drop.
pub struct PinnedPyBuffer(ffi::Py_buffer);

// SAFETY: The underlying buffer memory is pinned via `PyObject_GetBuffer` with
// `PyBUF_CONTIG_RO` while `PinnedPyBuffer` is alive on the caller's stack frame,
// preventing CPython/bytearray/mmap from reallocating or freeing the backing memory
// while Rayon worker threads read the slice during `py.detach`.
unsafe impl Send for PinnedPyBuffer {}
unsafe impl Sync for PinnedPyBuffer {}

impl Drop for PinnedPyBuffer {
    fn drop(&mut self) {
        Python::attach(|_py| unsafe {
            ffi::PyBuffer_Release(&mut self.0);
        });
    }
}

/// Zero-copy 1D contiguous byte input extracted from `bytes`, `bytearray`,
/// `memoryview`, `mmap`, or any 1-byte PEP 3118 buffer (strictly rejecting `str`).
pub enum ByteInput {
    Bytes {
        owner: Py<PyBytes>,
        ptr: NonNull<u8>,
        len: usize,
    },
    Buffer {
        _guard: PinnedPyBuffer,
        ptr: NonNull<u8>,
        len: usize,
    },
}

// SAFETY: Both `Py<PyBytes>` (immutable Python bytes) and `PinnedPyBuffer`
// (export-locked read-only buffer) keep their backing memory immutable and alive
// for the entire lifetime of `ByteInput`.
unsafe impl Send for ByteInput {}
unsafe impl Sync for ByteInput {}

impl<'a, 'py> FromPyObject<'a, 'py> for ByteInput {
    type Error = PyErr;

    fn extract(obj: Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        let py = obj.py();
        if obj.is_instance_of::<PyString>() {
            return Err(PyTypeError::new_err(
                "expected a contiguous byte buffer (bytes, bytearray, memoryview, or mmap), got str",
            ));
        }

        if let Ok(bytes) = obj.cast::<PyBytes>() {
            let slice = bytes.as_bytes();
            let ptr = NonNull::new(slice.as_ptr().cast_mut()).unwrap_or(NonNull::dangling());
            let len = slice.len();
            return Ok(Self::Bytes {
                owner: bytes.to_owned().unbind(),
                ptr,
                len,
            });
        }

        let mut view = MaybeUninit::<ffi::Py_buffer>::zeroed();
        let rc = unsafe {
            ffi::PyObject_GetBuffer(obj.as_ptr(), view.as_mut_ptr(), ffi::PyBUF_CONTIG_RO)
        };
        if rc != 0 {
            return Err(PyErr::take(py)
                .unwrap_or_else(|| PyTypeError::new_err("expected a contiguous 1D byte buffer")));
        }

        let guard = PinnedPyBuffer(unsafe { view.assume_init() });
        if guard.0.ndim > 1 || guard.0.itemsize != 1 {
            return Err(PyTypeError::new_err(
                "expected a 1D byte-oriented buffer with itemsize == 1",
            ));
        }

        let len = usize::try_from(guard.0.len).unwrap_or(0);
        let ptr = if len == 0 {
            NonNull::dangling()
        } else {
            NonNull::new(guard.0.buf.cast::<u8>()).unwrap_or(NonNull::dangling())
        };

        Ok(Self::Buffer {
            _guard: guard,
            ptr,
            len,
        })
    }
}

impl ByteInput {
    #[inline]
    pub fn as_slice(&self) -> &[u8] {
        let (ptr, len) = match self {
            Self::Bytes { ptr, len, .. } | Self::Buffer { ptr, len, .. } => (*ptr, *len),
        };
        if len == 0 {
            &[]
        } else {
            // SAFETY: `ptr` is valid for `len` bytes for the lifetime of `self`.
            unsafe { std::slice::from_raw_parts(ptr.as_ptr(), len) }
        }
    }
}

/// Typed read-only 1D PEP 3118 buffer view over a Rust-owned contiguous slice.
///
/// Holds an `Arc` to the owning container (`MappingBatch`, `Sketch`, `Record`, etc.)
/// so the returned `memoryview` remains valid even if the caller drops all other
/// references to the parent object.
#[pyclass(module = "rammappy._rammappy", name = "_ColumnBuffer", frozen)]
pub struct ColumnBuffer {
    _owner: Arc<dyn Send + Sync>,
    ptr: NonNull<c_void>,
    byte_len: isize,
    itemsize: isize,
    shape: [isize; 1],
    strides: [isize; 1],
    format: &'static CStr,
}

// SAFETY: The backing slice is immutable and owned by `_owner: Arc<dyn Send + Sync>`.
unsafe impl Send for ColumnBuffer {}
unsafe impl Sync for ColumnBuffer {}

/// Trait mapping primitive Rust element types to PEP 3118 format strings.
pub trait BufferElement: Copy + Send + Sync + 'static {
    const FORMAT: &'static CStr;
}

impl BufferElement for u8 {
    const FORMAT: &'static CStr = c"B";
}

impl BufferElement for i8 {
    const FORMAT: &'static CStr = c"b";
}

impl BufferElement for bool {
    const FORMAT: &'static CStr = c"?";
}

impl BufferElement for u32 {
    const FORMAT: &'static CStr = c"I";
}

impl BufferElement for i32 {
    const FORMAT: &'static CStr = c"i";
}

impl BufferElement for u64 {
    const FORMAT: &'static CStr = c"Q";
}

impl BufferElement for f64 {
    const FORMAT: &'static CStr = c"d";
}

impl ColumnBuffer {
    /// Construct a `memoryview` over `slice` kept alive by `owner`.
    ///
    /// # Safety
    /// `slice` must live inside the allocation kept alive by `owner` and must not
    /// be mutated or moved for the lifetime of `owner`.
    pub unsafe fn memoryview_from_slice<'py, T: BufferElement>(
        py: Python<'py>,
        owner: Arc<dyn Send + Sync>,
        slice: &[T],
    ) -> PyResult<Bound<'py, PyMemoryView>> {
        let itemsize = std::mem::size_of::<T>() as isize;
        let count = slice.len() as isize;
        let byte_len = count
            .checked_mul(itemsize)
            .ok_or_else(|| PyBufferError::new_err("buffer length overflow"))?;
        let ptr =
            NonNull::new(slice.as_ptr().cast::<c_void>().cast_mut()).unwrap_or(NonNull::dangling());

        let col = Bound::new(
            py,
            Self {
                _owner: owner,
                ptr,
                byte_len,
                itemsize,
                shape: [count],
                strides: [itemsize],
                format: T::FORMAT,
            },
        )?;
        PyMemoryView::from(col.as_any())
    }
}

#[pymethods]
impl ColumnBuffer {
    unsafe fn __getbuffer__(
        slf: Bound<'_, Self>,
        view: *mut ffi::Py_buffer,
        flags: c_int,
    ) -> PyResult<()> {
        if (flags & ffi::PyBUF_WRITABLE) == ffi::PyBUF_WRITABLE {
            return Err(PyBufferError::new_err(
                "rammappy buffer views are read-only",
            ));
        }
        let inner = slf.get();
        unsafe {
            (*view).buf = inner.ptr.as_ptr();
            (*view).len = inner.byte_len;
            (*view).readonly = 1;
            (*view).itemsize = inner.itemsize;
            (*view).format = if (flags & ffi::PyBUF_FORMAT) == ffi::PyBUF_FORMAT {
                inner.format.as_ptr().cast_mut()
            } else {
                std::ptr::null_mut()
            };
            (*view).ndim = 1;
            (*view).shape = if (flags & ffi::PyBUF_ND) == ffi::PyBUF_ND {
                inner.shape.as_ptr().cast_mut()
            } else {
                std::ptr::null_mut()
            };
            (*view).strides = if (flags & ffi::PyBUF_STRIDES) == ffi::PyBUF_STRIDES {
                inner.strides.as_ptr().cast_mut()
            } else {
                std::ptr::null_mut()
            };
            (*view).suboffsets = std::ptr::null_mut();
            (*view).internal = std::ptr::null_mut();
            (*view).obj = slf.into_ptr();
        }
        Ok(())
    }
}

/// Fill a read-only 1D byte (`'B'`) `Py_buffer` directly for an exporter `slf`.
///
/// # Safety
/// `view` must be a valid `Py_buffer*` from CPython's `bf_getbuffer` slot, and
/// `bytes` plus `shape_slot`/`stride_slot` must live inside `slf` (which is kept
/// alive via `(*view).obj = slf.into_ptr()`).
pub unsafe fn fill_readonly_byte_buffer<T>(
    slf: &Bound<'_, T>,
    view: *mut ffi::Py_buffer,
    flags: c_int,
    bytes: &[u8],
    shape_slot: &[isize; 1],
    stride_slot: &[isize; 1],
) -> PyResult<()> {
    if (flags & ffi::PyBUF_WRITABLE) == ffi::PyBUF_WRITABLE {
        return Err(PyBufferError::new_err("buffer is read-only"));
    }
    let ptr =
        NonNull::new(bytes.as_ptr().cast::<c_void>().cast_mut()).unwrap_or(NonNull::dangling());
    unsafe {
        (*view).buf = ptr.as_ptr();
        (*view).len = bytes.len() as isize;
        (*view).readonly = 1;
        (*view).itemsize = 1;
        (*view).format = if (flags & ffi::PyBUF_FORMAT) == ffi::PyBUF_FORMAT {
            c"B".as_ptr().cast_mut()
        } else {
            std::ptr::null_mut()
        };
        (*view).ndim = 1;
        (*view).shape = if (flags & ffi::PyBUF_ND) == ffi::PyBUF_ND {
            shape_slot.as_ptr().cast_mut()
        } else {
            std::ptr::null_mut()
        };
        (*view).strides = if (flags & ffi::PyBUF_STRIDES) == ffi::PyBUF_STRIDES {
            stride_slot.as_ptr().cast_mut()
        } else {
            std::ptr::null_mut()
        };
        (*view).suboffsets = std::ptr::null_mut();
        (*view).internal = std::ptr::null_mut();
        (*view).obj = slf.clone().into_ptr();
    }
    Ok(())
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<ColumnBuffer>()?;
    Ok(())
}
