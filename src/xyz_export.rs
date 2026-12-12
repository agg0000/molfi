//! XYZ-to-FI export shared by the main program and the export example.

use molfi_native::geometry::{Xyz, evaluate_coordinates, full_element_generators};
use molfi_native::{BASIS_NAME, FiBasis, MAX_DEGREE, distance_actions, distance_variable_count};
use std::ffi::OsString;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

enum Group {
    Full,
    None,
    Custom(PathBuf),
}

impl Group {
    fn name(&self) -> &'static str {
        match self {
            Self::Full => "full",
            Self::None => "none",
            Self::Custom(_) => "custom",
        }
    }

    fn generators(&self, elements: &[String]) -> Result<Vec<Vec<usize>>, String> {
        match self {
            Self::Full => Ok(full_element_generators(elements)),
            Self::None => Ok(Vec::new()),
            Self::Custom(path) => read_generators(path, elements),
        }
    }
}

const OPTIONS: &str = "<input.xyz> [--max-degree N] [--group full|none|custom] [--generators FILE] [--output FILE|-] [--generate-only]";

pub(crate) fn run(export: bool) -> ExitCode {
    let mut args = std::env::args_os().skip(1).peekable();
    let program = if export { "export_fi" } else { "molfi" };
    let default_degree = if export { 4 } else { 3 };
    if args
        .peek()
        .is_some_and(|arg| arg == "--help" || arg == "-h")
    {
        println!(
            "Usage: {program} {OPTIONS}\nDegree: 1..={MAX_DEGREE} (default {default_degree}). Default group: full.\nOutput: JSONL to FILE or '-' for stdout. Custom groups require --generators FILE (one 1-based atom permutation per line)."
        );
        return ExitCode::SUCCESS;
    }
    match execute(args, default_degree, export) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{program}: {error}\nUsage: {program} {OPTIONS}");
            ExitCode::FAILURE
        }
    }
}

fn execute(
    mut args: impl Iterator<Item = OsString>,
    mut degree: usize,
    export: bool,
) -> Result<(), String> {
    let mut input = None;
    let mut output = None;
    let mut generator_path = None;
    let mut group = None;
    let mut generate_only = false;
    while let Some(arg) = args.next() {
        match arg.to_str() {
            Some("--max-degree") => {
                degree = args
                    .next()
                    .and_then(|value| value.to_str()?.parse::<usize>().ok())
                    .filter(|value| (1..=MAX_DEGREE).contains(value))
                    .ok_or_else(|| {
                        format!("--max-degree requires an integer in 1..={MAX_DEGREE}")
                    })?;
            }
            Some("--group") if group.is_none() => {
                group = Some(match args.next().as_deref().and_then(|s| s.to_str()) {
                    Some("full") => "full",
                    Some("none") => "none",
                    Some("custom") => "custom",
                    _ => return Err("--group requires full, none, or custom".into()),
                });
            }
            Some("--generators") if generator_path.is_none() => {
                generator_path = Some(PathBuf::from(
                    args.next().ok_or("missing --generators filename")?,
                ));
            }
            Some("--output") if output.is_none() => {
                output = Some(PathBuf::from(
                    args.next().ok_or("missing --output filename")?,
                ));
            }
            Some("--generate-only") => generate_only = true,
            _ if arg.to_string_lossy().starts_with('-') => {
                return Err(format!(
                    "unknown or repeated option: {}",
                    arg.to_string_lossy()
                ));
            }
            _ if input.is_none() => input = Some(PathBuf::from(arg)),
            _ => {
                return Err(
                    "expected just one XYZ file; combine trajectory frames into that file".into(),
                );
            }
        }
    }
    let input = input.ok_or("missing XYZ input file")?;
    let group = match (group.unwrap_or("full"), generator_path) {
        ("full", None) => Group::Full,
        ("none", None) => Group::None,
        ("custom", Some(path)) => Group::Custom(path),
        ("custom", None) => return Err("--group custom requires --generators FILE".into()),
        _ => return Err("--generators requires --group custom".into()),
    };
    if generate_only && output.is_some() {
        return Err("--generate-only does not accept --output".into());
    }
    if export && !generate_only && output.is_none() {
        output = Some(PathBuf::from("-"));
    }
    let xyz = Xyz::read(&input)?;
    let atoms = xyz.elements.len();
    if atoms < 2 {
        return Err("distance-based FI requires at least two atoms".into());
    }
    let pairs = distance_variable_count(atoms)?;
    let generators = group.generators(&xyz.elements)?;
    let actions = distance_actions(atoms, &generators)?;
    if output.is_none() {
        println!(
            "xyz={} atoms={atoms} pairs={pairs} frames={} group={} generators={}",
            input.display(),
            xyz.frames.len(),
            group.name(),
            actions.len()
        );
        println!("degree monomials PIP product_rank new_FI orbit_ms rank_ms");
    }
    let basis = FiBasis::generate_with_progress(pairs, &actions, degree, |stats| {
        if output.is_none() {
            println!(
                "{:6} {:9} {:6} {:12} {:6} {:8.3} {:7.3}",
                stats.degree,
                stats.monomials,
                stats.pip_count,
                stats.product_rank,
                stats.fi_count,
                stats.orbit_time.as_secs_f64() * 1e3,
                stats.rank_time.as_secs_f64() * 1e3
            );
        }
    })?;
    if generate_only {
        return Ok(());
    }
    match output {
        Some(path) if path.as_os_str() == "-" => write_features(
            &basis,
            &xyz,
            &group,
            Some(BufWriter::new(io::stdout().lock())),
        ),
        Some(path) => {
            // Do not overwrite a trajectory or a previous feature export.
            let file = File::create_new(&path).map_err(|e| format!("{}: {e}", path.display()))?;
            if let Err(error) = write_features(&basis, &xyz, &group, Some(BufWriter::new(file))) {
                let cleanup = std::fs::remove_file(&path);
                return Err(match cleanup {
                    Ok(()) => format!("{}: {error}", path.display()),
                    Err(cleanup_error) => format!(
                        "{}: {error}; unable to remove incomplete output: {cleanup_error}",
                        path.display()
                    ),
                });
            }
            Ok(())
        }
        None => {
            write_features(&basis, &xyz, &group, None::<io::Sink>)?;
            println!("evaluated_frames={}", xyz.frames.len());
            Ok(())
        }
    }
}

fn write_features(
    basis: &FiBasis,
    xyz: &Xyz,
    group: &Group,
    mut out: Option<impl Write>,
) -> Result<(), String> {
    let io_error = |error: io::Error| error.to_string();
    if let Some(out) = out.as_mut() {
        let counts: Vec<_> = basis.stats().iter().map(|s| s.fi_count).collect();
        writeln!(out, "{{\"group\":\"{}\",\"variable\":\"distance\",\"basis\":\"{BASIS_NAME}\",\"degree_counts\":{counts:?}}}", group.name()).map_err(io_error)?;
    }
    for (frame, coordinates) in xyz.frames.iter().enumerate() {
        let (distances, fi) = evaluate_coordinates(basis, coordinates)
            .map_err(|error| format!("{error} at frame {frame}"))?;
        if let Some(out) = out.as_mut() {
            writeln!(
                out,
                "{{\"frame\":{frame},\"distance\":{distances:?},\"fi\":{fi:?}}}"
            )
            .map_err(io_error)?;
        }
    }
    if let Some(out) = out.as_mut() {
        out.flush().map_err(io_error)?;
    }
    Ok(())
}

fn read_generators(path: &Path, elements: &[String]) -> Result<Vec<Vec<usize>>, String> {
    let source = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut generators = Vec::new();
    for (line, text) in source.trim_start_matches('\u{feff}').lines().enumerate() {
        let text = text.split('#').next().unwrap_or_default();
        let mut fields = text.split_whitespace().peekable();
        if fields.peek().is_none() {
            continue;
        }
        let invalid = || {
            format!(
                "{}:{}: expected a 1-based permutation of the {} atoms",
                path.display(),
                line + 1,
                elements.len()
            )
        };
        let mut generator = Vec::new();
        let mut seen = vec![false; elements.len()];
        for (i, field) in fields.enumerate() {
            let j = field
                .parse::<usize>()
                .ok()
                .and_then(|value| value.checked_sub(1))
                .filter(|&j| j < elements.len() && !seen[j])
                .ok_or_else(invalid)?;
            if elements.get(i) != elements.get(j) {
                return Err(format!(
                    "{}:{}: permutation must preserve XYZ atom labels",
                    path.display(),
                    line + 1
                ));
            }
            seen[j] = true;
            generator.push(j);
        }
        if generator.len() != elements.len() {
            return Err(invalid());
        }
        generators.push(generator);
    }
    if generators.is_empty() {
        return Err(format!(
            "{}: no permutation generators; use --group none for the identity group",
            path.display()
        ));
    }
    Ok(generators)
}
