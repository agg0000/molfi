//! Python bindings for evaluating distance-based FI from Cartesian coordinates.

use crate::geometry::{evaluate_coordinates, full_element_generators};
use crate::{BASIS_NAME, FiBasis, MAX_DEGREE, distance_actions, distance_variable_count};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// A reusable FI basis for one atom-label sequence and permutation group.
#[pyclass(name = "FiBasis", module = "molfi", frozen)]
struct PyFiBasis {
    basis: FiBasis,
    atom_count: usize,
}

#[pymethods]
impl PyFiBasis {
    /// Custom generators are complete permutations of the zero-based atom indices.
    #[new]
    #[pyo3(signature = (elements, max_degree=3, *, group="full", generators=None))]
    fn new(
        py: Python<'_>,
        elements: Vec<String>,
        max_degree: usize,
        group: &str,
        generators: Option<Vec<Vec<usize>>>,
    ) -> PyResult<Self> {
        py.detach(|| -> Result<Self, String> {
            let atom_count = elements.len();
            if atom_count < 2 {
                return Err("distance-based FI requires at least two atoms".into());
            }
            let pairs = distance_variable_count(atom_count)?;
            let generators = match (group, generators) {
                ("full", None) => full_element_generators(&elements),
                ("none", None) => Vec::new(),
                ("custom", Some(generators)) if !generators.is_empty() => generators,
                ("custom", _) => {
                    return Err("group='custom' requires at least one generator".into());
                }
                ("full" | "none", Some(_)) => {
                    return Err("generators require group='custom'".into());
                }
                _ => return Err("group must be 'full', 'none', or 'custom'".into()),
            };
            let actions = distance_actions(atom_count, &generators)?;
            for generator in &generators {
                for (i, &j) in generator.iter().enumerate() {
                    if elements[i] != elements[j] {
                        return Err("permutation must preserve atom labels".into());
                    }
                }
            }
            let basis = FiBasis::generate(pairs, &actions, max_degree)?;
            Ok(Self { basis, atom_count })
        })
        .map_err(PyValueError::new_err)
    }

    /// Number of FI features at each degree, starting at degree one.
    #[getter]
    fn degree_counts(&self) -> Vec<usize> {
        self.basis.stats().iter().map(|s| s.fi_count).collect()
    }

    /// Return one FI feature vector from (n_atoms, 3) coordinates.
    fn evaluate(&self, py: Python<'_>, coordinates: Vec<[f64; 3]>) -> PyResult<Vec<f64>> {
        py.detach(|| self.evaluate_frame(&coordinates))
            .map_err(PyValueError::new_err)
    }

    /// Return one FI feature vector per frame from (n_frames, n_atoms, 3) coordinates.
    fn evaluate_batch(
        &self,
        py: Python<'_>,
        coordinates: Vec<Vec<[f64; 3]>>,
    ) -> PyResult<Vec<Vec<f64>>> {
        py.detach(|| {
            coordinates
                .iter()
                .enumerate()
                .map(|(frame, coordinates)| {
                    self.evaluate_frame(coordinates)
                        .map_err(|error| format!("frame {frame}: {error}"))
                })
                .collect::<Result<_, _>>()
        })
        .map_err(PyValueError::new_err)
    }
}

impl PyFiBasis {
    fn evaluate_frame(&self, coordinates: &[[f64; 3]]) -> Result<Vec<f64>, String> {
        if coordinates.len() != self.atom_count {
            return Err(format!(
                "expected {} atoms, got {}",
                self.atom_count,
                coordinates.len()
            ));
        }
        evaluate_coordinates(&self.basis, coordinates).map(|(_, fi)| fi)
    }
}

#[pymodule]
fn molfi(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyFiBasis>()?;
    module.add("BASIS_NAME", BASIS_NAME)?;
    module.add("MAX_DEGREE", MAX_DEGREE)?;
    Ok(())
}
