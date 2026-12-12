//! Permutation-invariant polynomial orbits and exact FI selection through degree seven.

use std::collections::HashMap;

mod basis;
pub use basis::{DegreeStats, FiBasis};

pub const MAX_DEGREE: usize = 7;
pub const BASIS_NAME: &str = "squarefree-lex-v1";
const UNASSIGNED: u32 = u32::MAX;
type SparseRow = Vec<(usize, i128)>;

/// Count unordered atom pairs, checking the supported range of variable indices.
pub fn distance_variable_count(atom_count: usize) -> Result<usize, String> {
    let pair_count = atom_count.saturating_mul(atom_count.saturating_sub(1)) / 2;
    if pair_count == 0 || pair_count > usize::from(u16::MAX) + 1 {
        return Err("pair count must be in 1..=65536".into());
    }
    Ok(pair_count)
}

/// Induce permutations on the lexicographically ordered pairs (i, j), i < j.
pub fn distance_actions(
    atom_count: usize,
    generators: &[Vec<usize>],
) -> Result<Vec<Vec<u16>>, String> {
    let pair_count = distance_variable_count(atom_count)?;
    generators
        .iter()
        .map(|generator| {
            let mut sorted = generator.clone();
            sorted.sort_unstable();
            if sorted.iter().copied().ne(0..atom_count) {
                return Err("invalid atom permutation".into());
            }
            let mut action = Vec::with_capacity(pair_count);
            for i in 0..atom_count {
                for j in i + 1..atom_count {
                    let a = generator[i].min(generator[j]);
                    let b = generator[i].max(generator[j]);
                    let preceding = a * (2 * atom_count - a - 1) / 2;
                    action.push((preceding + b - a - 1) as u16);
                }
            }
            Ok(action)
        })
        .collect()
}

pub struct Orbits<const D: usize> {
    variable_count: usize,
    // Rank sorted multisets in colexicographic order.
    rank_terms: Vec<[usize; D]>,
    labels: Vec<u32>,
    representatives: Vec<[u16; D]>,
    // Orbit IDs are assigned in colex order, independently of FI pivot order.
    lex_minima: Vec<[u16; D]>,
    actions: Vec<Vec<u16>>,
}

impl<const D: usize> Orbits<D> {
    pub fn generate(variable_count: usize, generators: &[Vec<u16>]) -> Result<Self, String> {
        let count = checked_label_count(variable_count, D)?;
        for action in generators {
            let mut sorted = action.to_vec();
            sorted.sort_unstable();
            if sorted
                .iter()
                .copied()
                .map(usize::from)
                .ne(0..variable_count)
            {
                return Err("invalid variable permutation".into());
            }
        }
        let rank_terms = (0..variable_count)
            .map(|i| std::array::from_fn(|k| binomial(i + k, k + 1) as usize))
            .collect();
        let mut labels = Vec::new();
        labels.try_reserve_exact(count).map_err(|e| {
            format!("cannot allocate degree {D} orbit labels ({count} entries): {e}")
        })?;
        labels.resize(count, UNASSIGNED);
        let mut table = Self {
            variable_count,
            rank_terms,
            labels,
            representatives: Vec::new(),
            lex_minima: Vec::new(),
            actions: generators.to_vec(),
        };
        let mut seed = [0; D];
        let mut queue = Vec::new();
        for rank in 0..table.labels.len() {
            if table.labels[rank] == UNASSIGNED {
                let orbit = table.representatives.len() as u32;
                table.representatives.push(seed);
                table.labels[rank] = orbit;
                queue.clear();
                queue.push(seed);
                let mut head = 0;
                let mut lex_min = seed;
                while head < queue.len() {
                    let term = queue[head];
                    lex_min = lex_min.min(term);
                    head += 1;
                    for action in generators {
                        let mut image = term.map(|index| action[usize::from(index)]);
                        image.sort_unstable();
                        let rank = table.rank(image);
                        if table.labels[rank] == UNASSIGNED {
                            table.labels[rank] = orbit;
                            queue.push(image);
                        }
                    }
                }
                table.lex_minima.push(lex_min);
            }
            advance(&mut seed, variable_count);
        }
        Ok(table)
    }

    pub fn monomial_count(&self) -> usize {
        self.labels.len()
    }

    pub fn representatives(&self) -> &[[u16; D]] {
        &self.representatives
    }

    /// Canonical feature column order within a degree.
    pub fn lexicographic_ids(&self) -> Vec<usize> {
        let mut ids: Vec<_> = (0..self.lex_minima.len()).collect();
        ids.sort_unstable_by_key(|&id| self.lex_minima[id]);
        ids
    }

    /// Return the orbit ID of a sorted tuple of distance-variable indices.
    pub fn orbit_id(&self, term: [u16; D]) -> Option<usize> {
        if term.iter().any(|&i| usize::from(i) >= self.variable_count)
            || term.windows(2).any(|pair| pair[0] > pair[1])
        {
            return None;
        }
        Some(self.label(term))
    }

    /// Evaluate every orbit sum at the given distance-variable values.
    pub fn evaluate(&self, values: &[f64]) -> Result<Vec<f64>, String> {
        if values.len() != self.variable_count {
            return Err("wrong number of distance variables".into());
        }
        let mut sums = vec![0.0; self.representatives.len()];
        let mut term = [0; D];
        for &id in &self.labels {
            let value: f64 = term.iter().map(|&i| values[usize::from(i)]).product();
            sums[id as usize] += value;
            advance(&mut term, self.variable_count);
        }
        Ok(sums)
    }

    fn append_selected(
        &self,
        values: &[f64],
        ids: &[usize],
        output: &mut Vec<f64>,
    ) -> Result<(), String> {
        if values.len() != self.variable_count {
            return Err("wrong number of distance variables".into());
        }
        if ids.is_empty() {
            return Ok(());
        }
        let start = output.len();
        output.resize(start + ids.len(), 0.0);
        let mut columns = vec![usize::MAX; self.representatives.len()];
        for (column, &id) in ids.iter().enumerate() {
            columns[id] = column;
        }
        let sums = &mut output[start..];
        let mut term = [0; D];
        for &id in &self.labels {
            if let Some(sum) = sums.get_mut(columns[id as usize]) {
                *sum += term
                    .iter()
                    .map(|&i| values[usize::from(i)])
                    .product::<f64>();
            }
            advance(&mut term, self.variable_count);
        }
        Ok(())
    }

    fn rank(&self, term: [u16; D]) -> usize {
        term.into_iter()
            .enumerate()
            .map(|(k, index)| self.rank_terms[usize::from(index)][k])
            .sum()
    }

    fn label(&self, term: [u16; D]) -> usize {
        self.labels[self.rank(term)] as usize
    }
}

fn checked_label_count(variables: usize, degree: usize) -> Result<usize, String> {
    if !(1..=MAX_DEGREE).contains(&degree) {
        return Err(format!("supported degrees are 1..={MAX_DEGREE}"));
    }
    if !(1..=usize::from(u16::MAX) + 1).contains(&variables) {
        return Err("supported variable counts are 1..=65536".into());
    }
    let count = binomial(variables + degree - 1, degree);
    if count >= u128::from(UNASSIGNED) {
        return Err(format!(
            "degree {degree}: {count} monomials exceed the 32-bit orbit table capacity"
        ));
    }
    if count * size_of::<u32>() as u128 > isize::MAX as u128 {
        return Err(format!(
            "degree {degree}: orbit labels exceed addressable allocation size"
        ));
    }
    Ok(count as usize)
}

fn binomial(n: usize, k: usize) -> u128 {
    if k > n {
        return 0;
    }
    (1..=k).fold(1, |value, j| value * (n + 1 - j) as u128 / j as u128)
}

fn advance<const D: usize>(term: &mut [u16; D], variable_count: usize) {
    for k in 0..D {
        let limit = term
            .get(k + 1)
            .map_or(variable_count - 1, |&v| usize::from(v));
        if usize::from(term[k]) < limit {
            term[k] += 1;
            term[..k].fill(0);
            return;
        }
    }
}

#[derive(Debug)]
pub struct FiSelection {
    /// Dimension of the subspace spanned by products of lower-degree invariants.
    pub product_rank: usize,
    /// Orbit sums that complement the product subspace.
    pub new_orbits: Vec<usize>,
}

// Lower-degree tables can have different const-generic degrees in the same basis.
trait OrbitLookup {
    fn variable_count(&self) -> usize;
    fn actions(&self) -> &[Vec<u16>];
    fn orbit_count(&self) -> usize;
    fn label_for(&self, term: &[u16]) -> usize;
}

impl<const D: usize> OrbitLookup for Orbits<D> {
    fn variable_count(&self) -> usize {
        self.variable_count
    }
    fn actions(&self) -> &[Vec<u16>] {
        &self.actions
    }
    fn orbit_count(&self) -> usize {
        self.representatives.len()
    }
    fn label_for(&self, term: &[u16]) -> usize {
        self.label(
            term.try_into()
                .expect("product split has the table's degree"),
        )
    }
}

pub fn select_degree_two(one: &Orbits<1>, two: &Orbits<2>) -> Result<FiSelection, String> {
    select_from_products(two, &[one])
}

pub fn select_degree_three(
    one: &Orbits<1>,
    two: &Orbits<2>,
    three: &Orbits<3>,
) -> Result<FiSelection, String> {
    select_from_products(three, &[one, two])
}

pub fn select_degree_four(
    one: &Orbits<1>,
    two: &Orbits<2>,
    three: &Orbits<3>,
    four: &Orbits<4>,
) -> Result<FiSelection, String> {
    select_from_products(four, &[one, two, three])
}

pub fn select_degree_five(
    one: &Orbits<1>,
    two: &Orbits<2>,
    three: &Orbits<3>,
    four: &Orbits<4>,
    five: &Orbits<5>,
) -> Result<FiSelection, String> {
    select_from_products(five, &[one, two, three, four])
}

// Hao et al., SI pp. S-10--S-11: take a complement of the decomposable
// subspace. Products of two PIPs span it: longer products can be regrouped
// into one of the splits k + (D-k). The columns of the original constraint
// matrix are the rows here, one per orbit sum.
fn select_from_products<const D: usize>(
    orbits: &Orbits<D>,
    lower: &[&dyn OrbitLookup],
) -> Result<FiSelection, String> {
    assert_eq!(lower.len(), D - 1);
    if D == 1 {
        return Ok(FiSelection {
            product_rank: 0,
            new_orbits: orbits.lexicographic_ids(),
        });
    }
    if lower
        .iter()
        .any(|table| table.variable_count() != orbits.variable_count)
    {
        return Err("orbit tables have different variable counts".into());
    }
    let mut offsets = [0; MAX_DEGREE / 2];
    let mut total = 0_usize;
    for k in 1..=D / 2 {
        offsets[k - 1] = total;
        let a = lower[k - 1].orbit_count();
        let b = lower[D - k - 1].orbit_count();
        let count = if k * 2 == D {
            a.checked_add(1)
                .and_then(|next| a.checked_mul(next))
                .map(|twice| twice / 2)
        } else {
            a.checked_mul(b)
        };
        total = count
            .and_then(|n| total.checked_add(n))
            .ok_or("product column count overflow")?;
    }
    let coefficients = |term| product_coefficients(term, lower, &offsets);
    if lower.iter().any(|table| table.actions() != orbits.actions) {
        // Independently constructed tables are permitted only if these product
        // coefficients are constant throughout each output orbit.
        let expected: Vec<_> = orbits
            .representatives
            .iter()
            .copied()
            .map(coefficients)
            .collect();
        let mut term = [0; D];
        for &id in &orbits.labels {
            if coefficients(term) != expected[id as usize] {
                return Err(
                    "lower-degree products are not invariant in the output orbit table".into(),
                );
            }
            advance(&mut term, orbits.variable_count);
        }
    }

    // Inferred from FIanalyzer examples: try repeated-variable orbits as
    // pivots first, breaking ties by the lex minimum, without filtering.
    let mut ids: Vec<_> = (0..orbits.lex_minima.len()).collect();
    ids.sort_unstable_by_key(|&id| {
        let term = orbits.lex_minima[id];
        (term.windows(2).all(|pair| pair[0] != pair[1]), term)
    });
    let mut pivots = HashMap::<usize, SparseRow>::new();
    let mut new_orbits = Vec::new();
    for id in ids {
        let mut row = coefficients(orbits.lex_minima[id]);
        loop {
            let Some(&(column, _)) = row.first() else {
                new_orbits.push(id);
                break;
            };
            match pivots.entry(column) {
                std::collections::hash_map::Entry::Occupied(pivot) => {
                    row = eliminate(&row, pivot.get())?;
                }
                std::collections::hash_map::Entry::Vacant(pivot) => {
                    pivot.insert(row);
                    break;
                }
            }
        }
    }
    new_orbits.sort_unstable_by_key(|&id| orbits.lex_minima[id]);
    Ok(FiSelection {
        product_rank: pivots.len(),
        new_orbits,
    })
}

fn product_coefficients<const D: usize>(
    term: [u16; D],
    lower: &[&dyn OrbitLookup],
    offsets: &[usize; MAX_DEGREE / 2],
) -> SparseRow {
    // A factorization assigns occurrences to two factors. For repeated
    // variables, accept only masks that take a prefix of each equal run,
    // so each distinct left submonomial is counted once.
    let mut columns = [0; (1 << (MAX_DEGREE - 1)) - 1];
    let mut count = 0;
    for mask in 1_u32..(1 << D) - 1 {
        let k = mask.count_ones() as usize;
        if k > D / 2 || (1..D).any(|i| term[i] == term[i - 1] && (mask >> (i - 1)) & 3 == 2) {
            continue;
        }
        let mut left = [0; MAX_DEGREE / 2];
        let mut right = [0; MAX_DEGREE - 1];
        let (mut a, mut b) = (0, 0);
        for (i, variable) in term.into_iter().enumerate() {
            if mask >> i & 1 == 1 {
                left[a] = variable;
                a += 1;
            } else {
                right[b] = variable;
                b += 1;
            }
        }
        let a = lower[k - 1].label_for(&left[..a]);
        let b = lower[D - k - 1].label_for(&right[..b]);
        let column = if D == 2 * k {
            // Count only one ordering for distinct orbit factors. If both
            // factors use the same orbit, keep both distinct monomial splits.
            if a > b {
                continue;
            }
            b * (b + 1) / 2 + a
        } else {
            a * lower[D - k - 1].orbit_count() + b
        };
        columns[count] = offsets[k - 1] + column;
        count += 1;
    }
    columns[..count].sort_unstable();
    let mut row = Vec::<(usize, i128)>::with_capacity(count);
    for &column in &columns[..count] {
        match row.last_mut() {
            Some((previous, coefficient)) if *previous == column => *coefficient += 1,
            _ => row.push((column, 1)),
        }
    }
    row
}

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

// Fraction-free row elimination, using gcd cancellation to limit growth.
fn eliminate(row: &SparseRow, pivot: &SparseRow) -> Result<SparseRow, String> {
    let (left, right) = (row[0].1, pivot[0].1);
    let divisor = i128::try_from(gcd(left.unsigned_abs(), right.unsigned_abs()))
        .map_err(|_| "exact FI elimination overflowed i128")?;
    let (left_scale, right_scale) = (right / divisor, left / divisor);
    let mut output = Vec::with_capacity(row.len() + pivot.len() - 2);
    let mut a = row[1..].iter().copied().peekable();
    let mut b = pivot[1..].iter().copied().peekable();
    let mut content = 0;
    while a.peek().is_some() || b.peek().is_some() {
        let column = a
            .peek()
            .map_or(usize::MAX, |entry| entry.0)
            .min(b.peek().map_or(usize::MAX, |entry| entry.0));
        let left = a
            .next_if(|entry| entry.0 == column)
            .map_or(0, |entry| entry.1);
        let right = b
            .next_if(|entry| entry.0 == column)
            .map_or(0, |entry| entry.1);
        let value = left
            .checked_mul(left_scale)
            .zip(right.checked_mul(right_scale))
            .and_then(|(u, v)| u.checked_sub(v))
            .ok_or("exact FI elimination overflowed i128")?;
        if value != 0 {
            output.push((column, value));
            content = gcd(content, value.unsigned_abs());
        }
    }
    if content > 1 {
        let content =
            i128::try_from(content).map_err(|_| "exact FI elimination overflowed i128")?;
        for (_, value) in &mut output {
            *value /= content;
        }
    }
    Ok(output)
}
