//! Serializes tests that drive OpenBabel. `openbabel_rs` locks per FFI call,
//! but OpenBabel's force fields are shared singletons, so a *sequence* of calls
//! from parallel tests can interleave.

use std::sync::{Mutex, MutexGuard, OnceLock};

/// Hold this for the duration of a test that calls into OpenBabel. Poisoning
/// is ignored so one failing test does not fail every later one.
pub fn ob_guard() -> MutexGuard<'static, ()> {
    static LOCK: OnceLock<Mutex<()>> = OnceLock::new();
    LOCK.get_or_init(|| Mutex::new(()))
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
}
