use crate::exceptions::alignment_err;
use pyo3::prelude::*;
use rayon::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};
use std::sync::{Arc, OnceLock};

/// Shared 1-thread bounding pool used ONLY around `rammap-core` routines that invoke
/// internal `par_iter()` (`Index::build`, `IndexBuilder::finish`, or `PAR_CHAIN`)
/// when `threads == 1`, preventing `rammap-core` from waking Rayon's global `num_cpus` pool.
static SINGLE_THREAD_POOL: OnceLock<ThreadPool> = OnceLock::new();

fn single_thread_pool() -> PyResult<&'static ThreadPool> {
    if let Some(pool) = SINGLE_THREAD_POOL.get() {
        return Ok(pool);
    }
    let built = ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .map_err(|e| alignment_err(format!("failed to build 1-thread Rayon pool: {e}")))?;
    let _ = SINGLE_THREAD_POOL.set(built);
    Ok(SINGLE_THREAD_POOL.get().expect("just initialized"))
}

/// Smart, clone-cheap Rayon execution policy:
/// - `threads == 1`: sequential execution directly on the detached calling thread;
///   uses a single lazy process-wide 1-thread bounding pool only around `rammap-core`
///   calls that invoke internal `par_iter()`.
/// - `threads == 0`: direct execution on Rayon's shared global pool (`num_cpus` threads).
/// - `threads > 1`: lazy `OnceLock<ThreadPool>` allocated only on first parallel call
///   and shared via `Arc` across `from_fasta` and immutable `with_*` copies.
#[derive(Clone)]
pub struct ExecutionPool {
    threads: usize,
    custom: Arc<OnceLock<ThreadPool>>,
}

impl ExecutionPool {
    #[inline]
    pub fn new(threads: usize) -> Self {
        Self {
            threads,
            custom: Arc::new(OnceLock::new()),
        }
    }

    #[inline]
    pub fn threads(&self) -> usize {
        self.threads
    }

    fn custom_pool(&self) -> PyResult<&ThreadPool> {
        debug_assert!(self.threads > 1);
        if let Some(pool) = self.custom.get() {
            return Ok(pool);
        }
        let built = ThreadPoolBuilder::new()
            .num_threads(self.threads)
            .build()
            .map_err(|e| alignment_err(format!("failed to build Rayon thread pool: {e}")))?;
        let _ = self.custom.set(built);
        Ok(self.custom.get().expect("just initialized"))
    }

    /// Prepare and run a closure that internally calls `rammap-core` `par_iter()`
    /// (`Index::build`, `IndexBuilder::finish`, or `PAR_CHAIN` single-query chaining),
    /// ensuring `threads == 1` never leaks onto Rayon's global multi-core pool.
    pub fn run_bounded<R: Send>(
        &self,
        py: Python<'_>,
        needs_bound_for_one: bool,
        f: impl FnOnce() -> R + Send,
    ) -> PyResult<R> {
        match self.threads {
            0 => Ok(py.detach(f)),
            1 => {
                if needs_bound_for_one {
                    let pool = single_thread_pool()?;
                    Ok(py.detach(|| pool.install(f)))
                } else {
                    Ok(py.detach(f))
                }
            }
            _ => {
                if needs_bound_for_one {
                    let pool = self.custom_pool()?;
                    Ok(py.detach(|| pool.install(f)))
                } else {
                    Ok(py.detach(f))
                }
            }
        }
    }

    /// Map a slice of inputs with per-worker scratch state `S`:
    /// - `threads == 1`: tight sequential loop directly on the calling OS thread
    ///   (or inside `single_thread_pool` only when `inner_uses_rayon` is true),
    ///   allocating `init()` once!
    /// - `threads == 0`: `par_iter().map_init(...)` on Rayon's shared global pool.
    /// - `threads > 1`: `par_iter().map_init(...)` on this instance's lazy `ThreadPool`.
    pub fn map_with_scratch<T, S, U, Init, MapFn>(
        &self,
        py: Python<'_>,
        items: &[T],
        inner_uses_rayon: bool,
        init: Init,
        map_fn: MapFn,
    ) -> PyResult<Vec<U>>
    where
        T: Sync,
        U: Send,
        Init: Fn() -> S + Sync + Send,
        MapFn: Fn(&mut S, &T) -> U + Sync + Send,
    {
        if items.is_empty() {
            return Ok(Vec::new());
        }
        match self.threads {
            1 => {
                let run_seq = || {
                    let mut state = init();
                    items.iter().map(|item| map_fn(&mut state, item)).collect()
                };
                if inner_uses_rayon {
                    let pool = single_thread_pool()?;
                    Ok(py.detach(|| pool.install(run_seq)))
                } else {
                    Ok(py.detach(run_seq))
                }
            }
            0 => Ok(py.detach(|| items.par_iter().map_init(init, map_fn).collect())),
            _ => {
                let pool = self.custom_pool()?;
                Ok(
                    py.detach(|| {
                        pool.install(|| items.par_iter().map_init(init, map_fn).collect())
                    }),
                )
            }
        }
    }
}
