#[path = "../examples/support/presets.rs"]
mod presets;

use molfi_native::geometry::full_element_generators;
use molfi_native::{
    Orbits, distance_actions, select_degree_five, select_degree_four, select_degree_three,
    select_degree_two,
};
use presets::Preset as System;

#[test]
fn mg4_si() {
    let system = System::named("mg4").unwrap();
    let actions = distance_actions(4, &system.generators()).unwrap();
    assert_eq!(
        actions,
        [
            vec![0, 3, 4, 1, 2, 5],
            vec![3, 1, 5, 0, 4, 2],
            vec![4, 5, 2, 3, 0, 1]
        ]
    );
    let one = Orbits::<1>::generate(6, &actions).unwrap();
    let two = Orbits::<2>::generate(6, &actions).unwrap();
    let three = Orbits::<3>::generate(6, &actions).unwrap();
    let quadratic = select_degree_two(&one, &two).unwrap();
    assert_eq!(one.representatives().len(), 1);
    assert_eq!(two.representatives().len(), 3);
    assert_eq!((quadratic.product_rank, quadratic.new_orbits.len()), (1, 2));
    for i in 0..6 {
        assert_eq!(one.orbit_id([i]), Some(0));
        for j in i..6 {
            let expected = if i == j {
                [0, 0]
            } else if i + j == 5 {
                [2, 3]
            }
            // opposite edges
            else {
                [0, 1]
            };
            assert_eq!(two.orbit_id([i, j]), two.orbit_id(expected));
        }
    }
    let x = [2., 3., 5., 7., 11., 13.];
    let f1 = one.evaluate(&x).unwrap()[0];
    let quadratic_values = two.evaluate(&x).unwrap();
    let value = |term| quadratic_values[two.orbit_id(term).unwrap()];
    assert_eq!(
        f1 * f1,
        value([0, 0]) + 2. * value([0, 1]) + 2. * value([2, 3])
    );
    assert_eq!(three.representatives().len(), 6);
    let cubic = select_degree_three(&one, &two, &three).unwrap();
    assert_eq!((cubic.product_rank, cubic.new_orbits.len()), (3, 3));
}

#[test]
fn cubic_rank_agrees_with_expanded_products() {
    for actions in [
        vec![],
        vec![vec![1, 2, 0, 3]],
        vec![vec![1, 0, 2, 3], vec![2, 1, 0, 3]],
    ] {
        let one = Orbits::<1>::generate(4, &actions).unwrap();
        let two = Orbits::<2>::generate(4, &actions).unwrap();
        let three = Orbits::<3>::generate(4, &actions).unwrap();
        let fi = select_degree_three(&one, &two, &three).unwrap();
        let cols = one.representatives().len() * two.representatives().len();
        let mut matrix = vec![vec![0_i128; cols]; three.representatives().len()];
        // Directly expand all products and extract the representative coefficient.
        for i in 0..4 {
            for j in 0..4 {
                for k in j..4 {
                    let mut term = [i, j, k];
                    term.sort_unstable();
                    let row = three.orbit_id(term).unwrap();
                    if term == three.representatives()[row] {
                        let col = one.orbit_id([i]).unwrap() * two.representatives().len()
                            + two.orbit_id([j, k]).unwrap();
                        matrix[row][col] += 1;
                    }
                }
            }
        }
        assert_eq!(fi.product_rank, dense_rank(matrix.clone()));
        for row in fi.new_orbits {
            let mut unit = vec![0; matrix.len()];
            unit[row] = 1;
            for (row, value) in matrix.iter_mut().zip(unit) {
                row.push(value);
            }
        }
        assert_eq!(dense_rank(matrix), three.representatives().len());
    }
}

#[test]
fn quartic_rank_agrees_with_expanded_products() {
    for actions in [vec![], vec![vec![1, 2, 0, 3]], vec![vec![1, 0, 2, 3]]] {
        let one = Orbits::<1>::generate(4, &actions).unwrap();
        let two = Orbits::<2>::generate(4, &actions).unwrap();
        let three = Orbits::<3>::generate(4, &actions).unwrap();
        let four = Orbits::<4>::generate(4, &actions).unwrap();
        let selection = select_degree_four(&one, &two, &three, &four).unwrap();

        let cubic_count = three.representatives().len();
        let quadratic_count = two.representatives().len();
        let linear_cubic_columns = one.representatives().len() * cubic_count;
        let columns = linear_cubic_columns + quadratic_count * (quadratic_count + 1) / 2;
        let mut matrix = vec![vec![0_i128; columns]; four.representatives().len()];
        let mut add_term = |mut monomial: [u16; 4], column| {
            monomial.sort_unstable();
            let row = four.orbit_id(monomial).unwrap();
            if monomial == four.representatives()[row] {
                matrix[row][column] += 1;
            }
        };

        // Multiply the complete lower-degree orbit sums and compare coefficients
        // of the representatives. Includes repeated factors and square columns.
        let quadratic_terms: Vec<_> = (0..4).flat_map(|i| (i..4).map(move |j| [i, j])).collect();
        for a in 0..4 {
            for &[b, c] in &quadratic_terms {
                for d in c..4 {
                    let column = one.orbit_id([a]).unwrap() * cubic_count
                        + three.orbit_id([b, c, d]).unwrap();
                    add_term([a, b, c, d], column);
                }
            }
        }
        for &[a, b] in &quadratic_terms {
            let left = two.orbit_id([a, b]).unwrap();
            for &[c, d] in &quadratic_terms {
                let right = two.orbit_id([c, d]).unwrap();
                if left <= right {
                    let column = linear_cubic_columns + right * (right + 1) / 2 + left;
                    add_term([a, b, c, d], column);
                }
            }
        }
        assert_eq!(selection.product_rank, dense_rank(matrix.clone()));
        for id in selection.new_orbits {
            for (row, coefficients) in matrix.iter_mut().enumerate() {
                coefficients.push(i128::from(row == id));
            }
        }
        assert_eq!(dense_rank(matrix), four.representatives().len());
    }
}

#[test]
fn quintic_rank_agrees_with_expanded_products() {
    fn terms<const D: usize>(start: u16) -> Vec<[u16; D]> {
        fn fill<const D: usize>(
            term: &mut [u16; D],
            at: usize,
            start: u16,
            out: &mut Vec<[u16; D]>,
        ) {
            if at == D {
                out.push(*term);
            } else {
                for i in start..4 {
                    term[at] = i;
                    fill(term, at + 1, i, out);
                }
            }
        }
        let mut out = Vec::new();
        fill(&mut [0; D], 0, start, &mut out);
        out
    }

    for actions in [vec![], vec![vec![1, 2, 0, 3]], vec![vec![1, 0, 2, 3]]] {
        let one = Orbits::<1>::generate(4, &actions).unwrap();
        let two = Orbits::<2>::generate(4, &actions).unwrap();
        let three = Orbits::<3>::generate(4, &actions).unwrap();
        let four = Orbits::<4>::generate(4, &actions).unwrap();
        let five = Orbits::<5>::generate(4, &actions).unwrap();
        let fi = select_degree_five(&one, &two, &three, &four, &five).unwrap();
        let q = four.representatives().len();
        let c = three.representatives().len();
        let offset = one.representatives().len() * q;
        let columns = offset + two.representatives().len() * c;
        let mut matrix = vec![vec![0_i128; columns]; five.representatives().len()];
        let mut add = |mut term: [u16; 5], column: usize| {
            term.sort_unstable();
            let row = five.orbit_id(term).unwrap();
            if term == five.representatives()[row] {
                matrix[row][column] += 1;
            }
        };
        for a in 0..4 {
            for [b, c, d, e] in terms::<4>(0) {
                add(
                    [a, b, c, d, e],
                    one.orbit_id([a]).unwrap() * q + four.orbit_id([b, c, d, e]).unwrap(),
                );
            }
        }
        for [a, b] in terms::<2>(0) {
            for [d, e, f] in terms::<3>(0) {
                add(
                    [a, b, d, e, f],
                    offset + two.orbit_id([a, b]).unwrap() * c + three.orbit_id([d, e, f]).unwrap(),
                );
            }
        }
        assert_eq!(fi.product_rank, dense_rank(matrix.clone()));
        for selected in fi.new_orbits {
            for (id, row) in matrix.iter_mut().enumerate() {
                row.push(i128::from(id == selected));
            }
        }
        assert_eq!(dense_rank(matrix), five.representatives().len());
    }
}

#[test]
fn fianalyzer_formula_sets_match_through_degree_five() {
    // Compare every term of every selected orbit, not just the FI counts.
    fn check<const D: usize>(table: &str, orbits: &Orbits<D>, ids: &[usize], pairs: usize) {
        let mut expected = Vec::new();
        for line in table.lines().filter(|line| !line.trim().is_empty()) {
            let (_, rhs) = line.split_once('=').unwrap();
            let terms: Vec<Vec<u16>> = rhs
                .trim()
                .trim_end_matches(';')
                .split('+')
                .map(|term| {
                    term.split('*')
                        .map(|v| {
                            v.trim()
                                .strip_prefix("r[")
                                .unwrap()
                                .strip_suffix(']')
                                .unwrap()
                                .parse()
                                .unwrap()
                        })
                        .collect()
                })
                .collect();
            if terms[0].len() != D {
                continue;
            }
            let mut formula = terms
                .into_iter()
                .map(|term| {
                    let mut term: [u16; D] = term.try_into().unwrap();
                    term.sort_unstable();
                    term
                })
                .collect::<Vec<_>>();
            formula.sort_unstable();
            expected.push(formula);
        }
        let mut actual = vec![Vec::new(); ids.len()];
        fn visit<const D: usize>(
            term: &mut [u16; D],
            at: usize,
            start: u16,
            pairs: u16,
            f: &mut impl FnMut([u16; D]),
        ) {
            if at == D {
                f(*term);
            } else {
                for i in start..pairs {
                    term[at] = i;
                    visit(term, at + 1, i, pairs, f);
                }
            }
        }
        visit(&mut [0; D], 0, 0, pairs as u16, &mut |term| {
            let id = orbits.orbit_id(term).unwrap();
            if let Some(column) = ids.iter().position(|&selected| selected == id) {
                actual[column].push(term);
            }
        });
        actual.sort_unstable();
        expected.sort_unstable();
        assert_eq!(actual, expected, "degree {D}");
    }

    for (name, table) in [
        ("o4", include_str!("fixtures/fianalyzer/O4.txt")),
        ("ch4", include_str!("fixtures/fianalyzer/CH4.txt")),
    ] {
        let system = System::named(name).unwrap();
        let n = system.elements.len();
        let pairs = n * (n - 1) / 2;
        let actions = distance_actions(n, &system.generators()).unwrap();
        let one = Orbits::<1>::generate(pairs, &actions).unwrap();
        let two = Orbits::<2>::generate(pairs, &actions).unwrap();
        let three = Orbits::<3>::generate(pairs, &actions).unwrap();
        let four = Orbits::<4>::generate(pairs, &actions).unwrap();
        let five = Orbits::<5>::generate(pairs, &actions).unwrap();
        check(table, &one, &one.lexicographic_ids(), pairs);
        check(
            table,
            &two,
            &select_degree_two(&one, &two).unwrap().new_orbits,
            pairs,
        );
        check(
            table,
            &three,
            &select_degree_three(&one, &two, &three).unwrap().new_orbits,
            pairs,
        );
        check(
            table,
            &four,
            &select_degree_four(&one, &two, &three, &four)
                .unwrap()
                .new_orbits,
            pairs,
        );
        check(
            table,
            &five,
            &select_degree_five(&one, &two, &three, &four, &five)
                .unwrap()
                .new_orbits,
            pairs,
        );
    }
}

// Exact elimination on the small reference matrices, independently of the
// sparse implementation. Normalize each row to limit coefficient growth.
fn dense_rank(mut matrix: Vec<Vec<i128>>) -> usize {
    let mut rank = 0;
    for col in 0..matrix[0].len() {
        let Some(pivot) = (rank..matrix.len()).find(|&row| matrix[row][col] != 0) else {
            continue;
        };
        matrix.swap(rank, pivot);
        for j in rank + 1..matrix.len() {
            let entry = matrix[j][col];
            if entry == 0 {
                continue;
            }
            let pivot_entry = matrix[rank][col];
            let (above, below) = matrix.split_at_mut(j);
            let pivot = &above[rank][col..];
            let row = &mut below[0][col..];
            for (value, &pivot_value) in row.iter_mut().zip(pivot) {
                *value = value
                    .checked_mul(pivot_entry)
                    .unwrap()
                    .checked_sub(pivot_value.checked_mul(entry).unwrap())
                    .unwrap();
            }
            let gcd = row.iter().fold(0, |mut a, &value| {
                let mut b = value.abs();
                while b != 0 {
                    (a, b) = (b, a % b);
                }
                a
            });
            if gcd > 1 {
                for value in row {
                    *value /= gcd;
                }
            }
        }
        rank += 1;
    }
    rank
}

fn counts(atom_count: usize, generators: &[Vec<usize>]) -> ([usize; 3], [usize; 3]) {
    let pairs = atom_count * (atom_count - 1) / 2;
    let actions = distance_actions(atom_count, generators).unwrap();
    let one = Orbits::<1>::generate(pairs, &actions).unwrap();
    let two = Orbits::<2>::generate(pairs, &actions).unwrap();
    let three = Orbits::<3>::generate(pairs, &actions).unwrap();
    let linear = one.representatives().len();
    (
        [
            linear,
            two.representatives().len(),
            three.representatives().len(),
        ],
        [
            linear,
            select_degree_two(&one, &two).unwrap().new_orbits.len(),
            select_degree_three(&one, &two, &three)
                .unwrap()
                .new_orbits
                .len(),
        ],
    )
}

#[test]
fn target_system_full_group_counts() {
    for (name, expected_pip, expected_fi) in [
        ("furan-dcne", [9, 76, 578], [9, 31, 134]),
        ("dmabn", [6, 41, 257], [6, 20, 81]),
    ] {
        let system = System::named(name).unwrap();
        assert_eq!(
            counts(system.elements.len(), &system.generators()),
            (expected_pip, expected_fi),
            "{name}"
        );
    }
}

#[test]
fn target_system_legacy_subgroup_counts() {
    for (name, expected_pip, expected_fi) in [
        ("furan-dcne", [61, 3013, 119817], [61, 1122, 11664]),
        ("dmabn", [69, 3604, 151233], [69, 1189, 12037]),
    ] {
        let system = System::named(name).unwrap();
        assert_eq!(
            counts(system.elements.len(), &system.local_generators()),
            (expected_pip, expected_fi),
            "{name}"
        );
    }
}

#[test]
fn hao_et_al_table_3_first_three_degrees() {
    type Case = (&'static str, &'static [(&'static str, usize)], usize);
    let cases: &[Case] = &[
        ("C2H7", &[("C", 2), ("H", 7)], 25),
        ("C3H9", &[("C", 3), ("H", 9)], 36),
        ("tropolone", &[("C", 7), ("H", 6), ("O", 2)], 107),
        ("naphthalene", &[("C", 10), ("H", 8)], 45),
        ("(H2O)4(HCl)", &[("H", 9), ("O", 4), ("Cl", 1)], 76),
    ];
    for &(name, composition, expected_total) in cases {
        let elements: Vec<_> = composition
            .iter()
            .flat_map(|&(element, count)| std::iter::repeat_n(element, count))
            .collect();
        let (_, new_fi) = counts(elements.len(), &full_element_generators(&elements));
        assert_eq!(new_fi.iter().sum::<usize>(), expected_total, "{name}");
    }
}

fn quartic_counts(elements: &[&str]) -> (usize, usize) {
    let n = elements.len();
    let pairs = n * (n - 1) / 2;
    let actions = distance_actions(n, &full_element_generators(elements)).unwrap();
    let one = Orbits::<1>::generate(pairs, &actions).unwrap();
    let two = Orbits::<2>::generate(pairs, &actions).unwrap();
    let three = Orbits::<3>::generate(pairs, &actions).unwrap();
    let four = Orbits::<4>::generate(pairs, &actions).unwrap();
    let selection = select_degree_four(&one, &two, &three, &four).unwrap();
    (four.representatives().len(), selection.new_orbits.len())
}

#[test]
fn hao_et_al_table_3_degree_four() {
    let cases = [
        (&[("C", 2), ("H", 7)][..], 50),
        (&[("C", 3), ("H", 9)][..], 79),
        (&[("C", 7), ("H", 6), ("O", 2)][..], 391),
        (&[("C", 10), ("H", 8)][..], 133),
        (&[("H", 9), ("O", 4), ("Cl", 1)][..], 220),
    ];
    for (composition, expected) in cases {
        let elements: Vec<_> = composition
            .iter()
            .flat_map(|&(element, count)| std::iter::repeat_n(element, count))
            .collect();
        assert_eq!(quartic_counts(&elements).1, expected, "{composition:?}");
    }
}

#[test]
fn quintic_counts_for_hao_et_al_table_3_systems() {
    for (carbons, hydrogens, expected) in [(2, 7, 166), (3, 9, 297)] {
        let elements: Vec<_> = std::iter::repeat_n("C", carbons)
            .chain(std::iter::repeat_n("H", hydrogens))
            .collect();
        let n = elements.len();
        let pairs = n * (n - 1) / 2;
        let actions = distance_actions(n, &full_element_generators(&elements)).unwrap();
        let one = Orbits::<1>::generate(pairs, &actions).unwrap();
        let two = Orbits::<2>::generate(pairs, &actions).unwrap();
        let three = Orbits::<3>::generate(pairs, &actions).unwrap();
        let four = Orbits::<4>::generate(pairs, &actions).unwrap();
        let five = Orbits::<5>::generate(pairs, &actions).unwrap();
        let fi = select_degree_five(&one, &two, &three, &four, &five).unwrap();
        assert_eq!(fi.new_orbits.len(), expected);
        if carbons == 3 {
            // Table 3 reports 298. A separate coefficient construction and
            // rank modulo a prime certify that at least this many PIPs are
            // decomposable over Q, without relying on i128 elimination.
            use std::collections::{BTreeMap, BTreeSet};
            const PRIME: i64 = 65_521;
            let mut pivots = BTreeMap::<_, BTreeMap<_, i64>>::new();
            for &term in five.representatives() {
                let mut row = BTreeMap::new();
                let mut seen = BTreeSet::new();
                for mask in 1_u8..31 {
                    let (left, right): (Vec<_>, Vec<_>) = (0..5).partition(|&i| mask >> i & 1 == 1);
                    let left: Vec<_> = left.iter().map(|&i| term[i]).collect();
                    let right: Vec<_> = right.iter().map(|&i| term[i]).collect();
                    if left.len() > 2 || !seen.insert(left.clone()) {
                        continue;
                    }
                    let key = match *left.as_slice() {
                        [a] => (
                            1,
                            one.orbit_id([a]).unwrap(),
                            four.orbit_id(right.try_into().unwrap()).unwrap(),
                        ),
                        [a, b] => (
                            2,
                            two.orbit_id([a, b]).unwrap(),
                            three.orbit_id(right.try_into().unwrap()).unwrap(),
                        ),
                        _ => unreachable!(),
                    };
                    *row.entry(key).or_insert(0_i64) += 1;
                }
                while let Some((&key, &coefficient)) = row.first_key_value() {
                    let Some(pivot) = pivots.get(&key) else {
                        pivots.insert(key, row);
                        break;
                    };
                    for value in row.values_mut() {
                        *value = (*value * pivot[&key]) % PRIME;
                    }
                    for (&col, &value) in pivot {
                        let entry = row.entry(col).or_default();
                        *entry = (*entry - coefficient * value).rem_euclid(PRIME);
                    }
                    row.retain(|_, value| *value != 0);
                }
            }
            assert_eq!(pivots.len(), fi.product_rank);
        }
    }
}
