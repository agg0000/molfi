//! XYZ input and geometry helpers for the standalone `fi-core` library.

pub mod geometry;

#[cfg(feature = "python")]
mod python;

pub use fi_core::*;
