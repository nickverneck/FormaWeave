// SPDX-License-Identifier: MIT OR Apache-2.0
pub use rayon::prelude::*;
#[cfg(feature = "gpu")]
pub mod gpu;
