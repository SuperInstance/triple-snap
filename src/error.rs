//! Error types for the `triple-snap` crate.

use core::fmt;

/// Errors that can occur during snapping or quantization.
///
/// All variants are deterministic and recoverable: the caller can inspect the
/// error and decide on an appropriate response.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SnapError {
    /// The input vector contains a `NaN` component.
    NaNInput,
    /// The input vector contains an infinite component.
    InfinityInput,
    /// The input vector is the zero vector `[0, 0]`.
    ///
    /// A zero vector has no direction, so it cannot be snapped to any
    /// particular Pythagorean direction.
    ZeroVector,
    /// The input vector has zero or more than two components.
    InvalidDimension,
    /// The manifold was built with zero valid states (internal error).
    EmptyManifold,
}

impl fmt::Display for SnapError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NaNInput => write!(f, "input vector contains NaN"),
            Self::InfinityInput => write!(f, "input vector contains infinity"),
            Self::ZeroVector => write!(f, "zero vector has no direction to snap"),
            Self::InvalidDimension => {
                write!(f, "input vector must have exactly two components")
            }
            Self::EmptyManifold => write!(f, "manifold contains no valid states"),
        }
    }
}

impl std::error::Error for SnapError {}

/// A `Result` alias for snapping operations.
pub type SnapResult<T> = Result<T, SnapError>;
