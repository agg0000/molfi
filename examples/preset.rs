//! Legacy named systems for reproducing the original group comparisons.

#[path = "support/presets.rs"]
mod presets;

use fi_core::{FiBasis, distance_actions};
use presets::Preset;

fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let usage = "Usage: preset <mg4|o4|ch4|furan-dcne|dmabn> [full|local] [max-degree]";
    let name = args.first().ok_or(usage)?;
    let system = Preset::named(name).ok_or(usage)?;
    let group = args.get(1).map_or("full", String::as_str);
    let generators = match group {
        "full" => system.generators(),
        "local" => system.local_generators(),
        _ => return Err(usage.into()),
    };
    let degree = args
        .get(2)
        .map_or(Ok(3), |s| s.parse().map_err(|_| usage))?;
    if args.len() > 3 {
        return Err(usage.into());
    }
    let atoms = system.elements.len();
    let actions = distance_actions(atoms, &generators)?;
    let basis = FiBasis::generate(atoms * (atoms - 1) / 2, &actions, degree)?;
    let counts: Vec<_> = basis.stats().iter().map(|s| s.fi_count).collect();
    println!("{name} group={group} degree_counts={counts:?}");
    Ok(())
}
