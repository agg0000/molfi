//! Runtime-degree FI API with degree-specialized orbit storage.

use crate::{
    FiSelection, MAX_DEGREE, OrbitLookup, Orbits, checked_label_count, select_from_products,
};
use std::time::{Duration, Instant};

pub struct DegreeStats {
    pub degree: usize,
    pub monomials: usize,
    pub pip_count: usize,
    pub product_rank: usize,
    pub fi_count: usize,
    pub orbit_time: Duration,
    pub rank_time: Duration,
}

struct Degree<const D: usize> {
    orbits: Orbits<D>,
    selection: FiSelection,
}

trait BasisDegree: Send + Sync {
    fn lookup(&self) -> &dyn OrbitLookup;
    fn evaluate(&self, values: &[f64], output: &mut Vec<f64>, selected: bool)
    -> Result<(), String>;
}

impl<const D: usize> BasisDegree for Degree<D> {
    fn lookup(&self) -> &dyn OrbitLookup {
        &self.orbits
    }

    fn evaluate(
        &self,
        values: &[f64],
        output: &mut Vec<f64>,
        selected: bool,
    ) -> Result<(), String> {
        if selected {
            self.orbits
                .append_selected(values, &self.selection.new_orbits, output)?;
        } else {
            output.extend(self.orbits.evaluate(values)?);
        }
        Ok(())
    }
}

/// A graded FI basis for any supplied permutation action on the variables.
pub struct FiBasis {
    degrees: Vec<Box<dyn BasisDegree>>,
    stats: Vec<DegreeStats>,
}

impl FiBasis {
    /// Generate degrees 1 through `max_degree`, inclusive.
    pub fn generate(
        variable_count: usize,
        actions: &[Vec<u16>],
        max_degree: usize,
    ) -> Result<Self, String> {
        Self::generate_with_progress(variable_count, actions, max_degree, |_| {})
    }

    /// As `generate`, reporting after each completed degree.
    pub fn generate_with_progress(
        variable_count: usize,
        actions: &[Vec<u16>],
        max_degree: usize,
        mut progress: impl FnMut(&DegreeStats),
    ) -> Result<Self, String> {
        // Monomial counts are nondecreasing, so check the most expensive
        // table before doing work, separately from checking degree support.
        checked_label_count(variable_count, max_degree)?;
        let mut basis = Self {
            degrees: Vec::with_capacity(max_degree),
            stats: Vec::with_capacity(max_degree),
        };
        for degree in 1..=max_degree {
            let result = match degree {
                1 => basis.push::<1>(variable_count, actions),
                2 => basis.push::<2>(variable_count, actions),
                3 => basis.push::<3>(variable_count, actions),
                4 => basis.push::<4>(variable_count, actions),
                5 => basis.push::<5>(variable_count, actions),
                6 => basis.push::<6>(variable_count, actions),
                7 => basis.push::<7>(variable_count, actions),
                _ => unreachable!("validated maximum degree {MAX_DEGREE}"),
            };
            result.map_err(|e| format!("generating degree {degree}: {e}"))?;
            progress(&basis.stats[degree - 1]);
        }
        Ok(basis)
    }

    fn push<const D: usize>(
        &mut self,
        variables: usize,
        actions: &[Vec<u16>],
    ) -> Result<(), String> {
        let start = Instant::now();
        let orbits = Orbits::<D>::generate(variables, actions)?;
        let orbit_time = start.elapsed();
        let lower: Vec<_> = self.degrees.iter().map(|degree| degree.lookup()).collect();
        let start = Instant::now();
        let selection = select_from_products(&orbits, &lower)?;
        self.stats.push(DegreeStats {
            degree: D,
            monomials: orbits.monomial_count(),
            pip_count: orbits.representatives().len(),
            product_rank: selection.product_rank,
            fi_count: selection.new_orbits.len(),
            orbit_time,
            rank_time: start.elapsed(),
        });
        self.degrees.push(Box::new(Degree { orbits, selection }));
        Ok(())
    }

    pub fn stats(&self) -> &[DegreeStats] {
        &self.stats
    }

    /// Evaluate FI columns ordered by degree and then lexicographic representative.
    pub fn evaluate(&self, values: &[f64]) -> Result<Vec<f64>, String> {
        self.evaluate_basis(values, true)
    }

    /// Evaluate all PIP orbit sums, including products omitted from the FI basis.
    pub fn evaluate_pips(&self, values: &[f64]) -> Result<Vec<f64>, String> {
        self.evaluate_basis(values, false)
    }

    fn evaluate_basis(&self, values: &[f64], selected: bool) -> Result<Vec<f64>, String> {
        let mut output = Vec::new();
        for degree in &self.degrees {
            degree.evaluate(values, &mut output, selected)?;
        }
        Ok(output)
    }
}
