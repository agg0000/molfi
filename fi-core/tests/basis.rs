use fi_core::{FiBasis, MAX_DEGREE};

#[test]
fn symmetric_variables_require_a_new_invariant_at_every_degree_through_seven() {
    // The ring for the full symmetric group on seven variables is generated
    // freely by elementary symmetric polynomials of degrees 1 through 7.
    let actions: Vec<_> = (1..7)
        .map(|j| {
            let mut action: Vec<u16> = (0..7).collect();
            action.swap(0, j);
            action
        })
        .collect();
    let mut completed = Vec::new();
    let basis = FiBasis::generate_with_progress(7, &actions, MAX_DEGREE, |s| {
        completed.push(s.degree);
    })
    .unwrap();
    assert_eq!(completed, (1..=7).collect::<Vec<_>>());
    for stats in basis.stats() {
        assert_eq!(stats.fi_count, 1, "degree {}", stats.degree);
        assert_eq!(stats.product_rank + 1, stats.pip_count);
    }

    let values = [1., 2., 3., 4., 5., 6., 7.];
    let mut elementary = [0.; 8];
    elementary[0] = 1.;
    for value in values {
        for degree in (1..=7).rev() {
            elementary[degree] += value * elementary[degree - 1];
        }
    }
    assert_eq!(basis.evaluate(&values).unwrap(), elementary[1..]);
    for action in actions {
        let permuted: Vec<_> = action.iter().map(|&i| values[usize::from(i)]).collect();
        assert_eq!(basis.evaluate(&permuted).unwrap(), elementary[1..]);
    }
    let partial = FiBasis::generate(7, &[], 1).unwrap();
    assert_eq!(partial.evaluate(&values).unwrap(), values);
}

#[test]
fn rejects_unsupported_degrees_and_checks_label_capacity_before_generation() {
    for degree in [0, 8] {
        let error = FiBasis::generate(7, &[], degree).err().unwrap();
        assert!(error.contains("supported degrees are 1..=7"));
    }
    let error = FiBasis::generate_with_progress(150, &[], 7, |_| {
        panic!("capacity check must happen before the first degree")
    })
    .err()
    .unwrap();
    assert!(error.contains("degree 7:"));
    assert!(error.contains("32-bit orbit table capacity"));
}
