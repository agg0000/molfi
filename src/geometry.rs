//! XYZ input and geometry helpers, independent of any named molecular system.

use fi_core::FiBasis;
use std::io::BufRead;
use std::path::Path;

/// A trajectory with one fixed atom-label sequence, in XYZ row order.
pub struct Xyz {
    pub elements: Vec<String>,
    pub frames: Vec<Vec<[f64; 3]>>,
}

impl Xyz {
    pub fn read(path: &Path) -> Result<Self, String> {
        let file = std::fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
        Self::parse(std::io::BufReader::new(file)).map_err(|e| format!("{}: {e}", path.display()))
    }

    pub fn parse(input: impl BufRead) -> Result<Self, String> {
        let mut lines = input.lines();
        let mut trajectory = Self {
            elements: Vec::new(),
            frames: Vec::new(),
        };
        let mut first_line = true;
        while let Some(line) = lines.next() {
            let line = line.map_err(|e| e.to_string())?;
            let header = if first_line {
                line.trim_start_matches('\u{feff}')
            } else {
                &line
            };
            first_line = false;
            if header.trim().is_empty() {
                continue;
            }
            let frame = trajectory.frames.len() + 1;
            let count = header
                .trim()
                .parse::<usize>()
                .ok()
                .filter(|&n| n > 0)
                .ok_or_else(|| format!("frame {frame}: expected a positive XYZ atom count"))?;
            if frame > 1 && count != trajectory.elements.len() {
                return Err(format!(
                    "frame {frame}: expected {} XYZ atoms, got {count}",
                    trajectory.elements.len()
                ));
            }
            lines
                .next()
                .ok_or_else(|| format!("frame {frame}: missing XYZ comment line"))?
                .map_err(|e| e.to_string())?;
            let mut coordinates = Vec::new();
            for i in 0..count {
                let atom = i + 1;
                let row = lines
                    .next()
                    .ok_or_else(|| format!("frame {frame}: missing XYZ row for atom {atom}"))?
                    .map_err(|e| e.to_string())?;
                let mut fields = row.split_whitespace();
                let label = fields
                    .next()
                    .ok_or_else(|| format!("frame {frame}: missing label at atom {atom}"))?;
                if frame == 1 {
                    trajectory.elements.push(label.to_owned());
                } else if trajectory.elements[i] != label {
                    return Err(format!(
                        "frame {frame}: expected label {} at atom {atom}, got {label}",
                        trajectory.elements[i]
                    ));
                }
                let mut xyz = [0.0; 3];
                for axis in &mut xyz {
                    *axis = fields
                        .next()
                        .and_then(|s| s.parse::<f64>().ok())
                        .filter(|v| v.is_finite())
                        .ok_or_else(|| {
                            format!("frame {frame}: invalid coordinate at atom {atom}")
                        })?;
                }
                coordinates.push(xyz);
            }
            trajectory.frames.push(coordinates);
        }
        if trajectory.frames.is_empty() {
            return Err("expected at least one XYZ frame".into());
        }
        Ok(trajectory)
    }
}

/// Use the first index of each element as the center of its star transpositions.
/// Supply distinct labels for isotopes if they must be treated as different types.
pub fn full_element_generators(elements: &[impl AsRef<str>]) -> Vec<Vec<usize>> {
    let mut first_indices = std::collections::HashMap::new();
    let mut generators = Vec::new();
    for (i, element) in elements.iter().enumerate() {
        let first = *first_indices.entry(element.as_ref()).or_insert(i);
        if first != i {
            let mut permutation: Vec<_> = (0..elements.len()).collect();
            permutation.swap(first, i);
            generators.push(permutation);
        }
    }
    generators
}

pub fn pair_distances(coordinates: &[[f64; 3]]) -> Vec<f64> {
    let mut distances = Vec::new();
    for (i, a) in coordinates.iter().enumerate() {
        for b in &coordinates[i + 1..] {
            let dx = a[0] - b[0];
            let dy = a[1] - b[1];
            let dz = a[2] - b[2];
            distances.push(dx.hypot(dy).hypot(dz));
        }
    }
    distances
}

/// Evaluate the chosen distance-based FI basis on one Cartesian geometry.
pub fn evaluate_coordinates(
    basis: &FiBasis,
    coordinates: &[[f64; 3]],
) -> Result<(Vec<f64>, Vec<f64>), String> {
    if coordinates.iter().flatten().any(|v| !v.is_finite()) {
        return Err("non-finite Cartesian coordinate".into());
    }
    let distances = pair_distances(coordinates);
    let fi = basis.evaluate(&distances)?;
    if distances.iter().chain(&fi).any(|v| !v.is_finite()) {
        return Err("non-finite distance or FI".into());
    }
    Ok((distances, fi))
}
