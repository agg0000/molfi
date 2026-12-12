#[path = "../src/xyz_export.rs"]
mod xyz_export;

fn main() -> std::process::ExitCode {
    xyz_export::run(true)
}
