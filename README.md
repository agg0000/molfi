# MolFI

Fundamental invariants for molecular geometries. MolFI builds from source on
Linux (including WSL) and Windows. The executable and Python extension have
been tested on Ubuntu 24.04 LTS under WSL 2 and on Windows, both on x86-64.
The Python extension was tested with CPython 3.12 on both platforms.

## Executable

### Build once and run the executable

To build from source, install a Rust toolchain with Cargo and a C linker
(`build-essential` on Ubuntu). Build from the `molfi` repository root.

```sh
cargo build --release --bin molfi
```

After building, run the executable directly to export FI. Replace
`trajectory.xyz` with the path to your XYZ file.

**Linux or WSL**

```sh
./target/release/molfi trajectory.xyz --max-degree 5 --output features-fi5.jsonl
```

**Windows PowerShell**

```powershell
.\target\release\molfi.exe trajectory.xyz --max-degree 5 --output features-fi5.jsonl
```

If you build in WSL and PowerShell from the same checkout, set a separate target
folder in WSL with `export CARGO_TARGET_DIR="$PWD/target/wsl-linux"` before
building. Then run `./target/wsl-linux/release/molfi` with the same arguments.

### Run or test with Cargo

```sh
cargo run --release --bin molfi -- molecule.xyz --max-degree 7 --generate-only
cargo run --release --bin molfi -- trajectory.xyz --max-degree 5 --output features-fi5.jsonl
cargo test --release --workspace --all-targets
```

The input can be a single geometry or a concatenated XYZ trajectory of a
system with at least two atoms. Each frame has an atom count, a comment line
(which may be empty), and rows of `label x y z`. All frames must have the same
atom count and label order. Distances use the input coordinate units.

The default `--group full` allows every permutation among atoms whose XYZ labels
match. Use `--group none` for the identity group or `--group custom --generators
FILE` to specify a subgroup. Each nonempty line in `FILE` lists one complete
atom permutation by 1-based XYZ row index. A line `1 3 2` swaps rows 2 and 3 in
a three-atom geometry, so their labels must match. Lines can contain `#`
comments. The group is determined by the chosen permutations and XYZ labels.

The CLI generates a single basis for the entire file. `--max-degree` accepts
1 through 7 and defaults to 3. Without `--output` the CLI reports per-degree
counts and evaluates all frames. `--generate-only` skips frame evaluation.
`--output FILE` creates a new JSONL file and `--output -` writes JSONL to stdout.
The first JSONL record describes the basis and counts by degree. Each remaining
record contains the zero-based frame index, pair distances in XYZ pair order,
and FI values ordered by degree and then by lexicographic orbit representative.

## Python

Install the PyO3 extension from the `molfi` repository root using the Python environment
that will import it. The source build uses the Rust toolchain from the previous
section.

On Linux or WSL, create a virtual environment if needed. Ubuntu's system
Python uses the `python3-venv` package for this step.

```sh
python3 -m venv .venv-linux
.venv-linux/bin/python -m pip install .
.venv-linux/bin/python -c 'import molfi; print(molfi.MAX_DEGREE)'
```

On Windows PowerShell, use a Windows Python environment.

```powershell
python -m venv .venv-windows
.\.venv-windows\Scripts\python.exe -m pip install .
.\.venv-windows\Scripts\python.exe -c 'import molfi; print(molfi.MAX_DEGREE)'
```

With an existing virtual environment or Conda environment, run
`python -m pip install .` directly in that environment.

Parse XYZ on the Python side and pass the atom labels and Cartesian coordinates
in the same order. Build one basis per atom order, symmetry group, and degree
limit, then reuse it for all frames. For example, after parsing a frame with
ASE, use `molfi.FiBasis(atoms.get_chemical_symbols())` and
`basis.evaluate(atoms.get_positions())`.

```python
import molfi

basis = molfi.FiBasis(["Li", "F", "F"], max_degree=7)
coordinates = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0]]
fi = basis.evaluate(coordinates)              # list[float]
features = basis.evaluate_batch([coordinates])  # list of feature vectors
print(basis.degree_counts)                    # FI counts by degree
```

The Python group defaults to `full` and accepts `none` for the identity group.
For `group="custom"`, pass `generators=[[0, 2, 1]]` for the atom exchange in
this example. Python generators use zero-based atom indices. Feature order
matches the executable's JSONL `fi` field for the same group and degree.

The Cargo `python` feature enables PyO3 when building the extension. A plain
`cargo build --bin molfi` builds the executable without a Python interpreter.

## Library

Use the standalone [`fi-core`](fi-core) crate as a path dependency. It takes
variable counts and permutation generators. For pair distances,
`distance_variable_count` and `distance_actions` give the count and variable
permutations from the atom count and zero-based atom permutations. Call
`FiBasis::generate` once and `FiBasis::evaluate` for each geometry. The
`molfi` crate provides the XYZ parser and pair-distance evaluation helpers.

The `squarefree-lex-v1` basis uses the product-space rank criterion of Hao
et al. (2025, Supporting Information pp. S-10–S-11), with the pivot order
inferred from the FIanalyzer examples. It tries repeated-variable orbit sums
before square-free ones, in lexicographic order within each class, and selects
nonpivot columns.
The O₄ and CH₄ formula sets match through degree 5. Existing features and
models generated with an older basis require re-export and retraining even
when the feature count is unchanged.

Generation requires a dense orbit-label table. The generator checks the maximum
requested degree against the 32-bit table capacity before building orbits.
Jobs within that limit can still require substantial memory or time.

## Examples

```sh
cargo run --release --example preset -- ch4 full 7
cargo run --release --example preset -- furan-dcne local 3
cargo run --release --example export_fi -- trajectory.xyz --max-degree 5 --output features-fi5.jsonl
```

`preset` keeps the original Mg₄, O₄, CH₄, Furan–DCNE and DMABN group comparisons.
`export_fi` uses the same XYZ interface as the CLI and defaults to degree 4 and
JSONL on stdout. The Python Furan–DCNE benchmark uses degree-4 and degree-5
exports. For full-group Furan–DCNE, the FI counts through degree 5 are
`[9, 31, 134, 695, 3982]`. The fifth-degree orbit-label table alone takes about
1.55 GiB for Furan–DCNE and 13.29 GiB for DMABN.

## References

- Hao, Y., Lu, X., Fu, B., and Zhang, D. H. **New Algorithms to Generate
  Permutationally Invariant Polynomials and Fundamental Invariants for
  Potential Energy Surface Fitting.** *J. Chem. Theory Comput.* **2025**,
  *21* (3), 1046–1053. [DOI 10.1021/acs.jctc.4c01447](https://doi.org/10.1021/acs.jctc.4c01447)
  links to the article. The free Supporting Information PDF is available in the
  Supporting Information section of the [ACS article page](https://pubs.acs.org/doi/10.1021/acs.jctc.4c01447).
- MolFI uses FIanalyzer’s O₄ and CH₄ formula tables as regression fixtures.
  [FIanalyzer source repository on Gitee](https://gitee.com/hao-yiping/FIanalyzer)
