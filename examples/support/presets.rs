use molfi_native::geometry::full_element_generators;

pub struct Preset {
    pub elements: &'static [&'static str],
    local_swaps: &'static [&'static [(usize, usize)]],
}

impl Preset {
    pub fn named(name: &str) -> Option<Self> {
        match name {
            "mg4" => Some(Self {
                elements: &["Mg"; 4],
                local_swaps: &[&[(1, 2)], &[(1, 3)], &[(1, 4)]],
            }),
            "o4" => Some(Self {
                elements: &["O"; 4],
                local_swaps: &[&[(1, 2)], &[(1, 3)], &[(1, 4)]],
            }),
            "ch4" => Some(Self {
                elements: &["C", "H", "H", "H", "H"],
                local_swaps: &[&[(2, 3)], &[(2, 4)], &[(2, 5)]],
            }),
            "furan-dcne" => Some(Self {
                elements: &[
                    "O", "C", "C", "C", "C", "H", "H", "H", "H", "N", "N", "C", "C", "C", "C", "H",
                    "H",
                ],
                local_swaps: &[
                    &[(2, 3), (4, 5), (6, 7), (8, 9)],
                    &[(10, 11), (14, 15), (16, 17)],
                ],
            }),
            "dmabn" => Some(Self {
                elements: &[
                    "C", "C", "C", "C", "C", "C", "C", "N", "N", "C", "C", "H", "H", "H", "H", "H",
                    "H", "H", "H", "H", "H",
                ],
                local_swaps: &[
                    &[(1, 5), (2, 4), (12, 15), (13, 14)],
                    &[(10, 11), (16, 19), (17, 21), (18, 20)],
                    &[(16, 17)],
                    &[(17, 18)],
                ],
            }),
            _ => None,
        }
    }

    /// Generators of the full product of symmetric groups by element.
    pub fn generators(&self) -> Vec<Vec<usize>> {
        full_element_generators(self.elements)
    }

    /// Legacy element-preserving subgroup retained for comparison.
    pub fn local_generators(&self) -> Vec<Vec<usize>> {
        self.local_swaps
            .iter()
            .map(|swaps| {
                let mut generator: Vec<_> = (0..self.elements.len()).collect();
                for &(a, b) in *swaps {
                    generator.swap(a - 1, b - 1);
                }
                generator
            })
            .collect()
    }
}
