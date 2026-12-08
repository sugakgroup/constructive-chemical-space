# Constructive Chemical Space (CCS)

Reference implementation for *Defining Chemical Space Constructively*.

CCS distinguishes **constitution**, **electron allocation**, and **construction**:

- Constitution: nuclear identities, direct connections and total electron count, `M = (C_X, S, N_e)`.
- Electron allocation: electrons assigned to nuclei, allocation at each connection endpoint, and unassigned electrons.
- Construction: core words over `Nuc`, `Ele` and `Con`, extended words for editing a form, and practical words for macros and hydrogen completion.

The authoritative formal definitions are in the manuscript's Supporting Information (SI Sections S1–S4). Worked examples and the fixed-index `W(D)` convention are in SI Section S5. Neither nucleus indices nor construction histories are intrinsic molecular identity fields.

## Install

Python **3.10 or later** is supported. From a checkout of this repository:

~~~bash
python -m pip install -e .
~~~

For drawing, RDKit conversion and local testing:

~~~bash
python -m pip install -e ".[dev]"
~~~

The core package has no mandatory third-party runtime dependencies. Visualization is optional; see the `visualization` extra in [pyproject.toml](pyproject.toml).

## Quick start

Construct a form from an explicit word, then obtain its constitution:

~~~python
from constructive_chemical_space import Nuc, Con, Word

word = Word([
    Nuc("O"), Nuc("H"), Nuc("H"),
    Con(0, 1, 1, 1),
    Con(0, 2, 1, 1),
])
form = word.replay()                     # ElectronAllocation
constitution = form.to_constitution()   # Constitution
assert constitution.num_electrons == 10
~~~

`Nuc(X, n=None, u=0)` installs a nucleus with `n` assigned electrons (default `Z(X)`), **not** a formal charge. `Con(i, j, ai, aj)` uses temporary nucleus addresses and contributes a direct connection if applicable; an inapplicable `Con` is a complete no-op. `Ele()` adds an unassigned electron.

`Word.replay()`, `ExtendedWord.replay()` and `PracticalWord.replay()` accept `on_inapplicable`.
The default (`"warn"`) reports a skipped operation and continues. Use
`word.replay(on_inapplicable="error")` to stop at the first such operation,
or `word.replay(on_inapplicable="silent")` when skipped operations are intentional.

Constitutional equality is index-independent:

~~~python
from constructive_chemical_space import Constitution

a = Constitution.from_indexed(["O", "H", "H"], [(0, 1), (0, 2)], 10)
b = Constitution.from_indexed(["H", "O", "H"], [(1, 0), (1, 2)], 10)
assert a == b
~~~

For any well-formed electron-allocation form `D`, `D.to_word(order=...)` constructs a replay witness. Supply an explicit sequence of the *same nuclei* when token-order reproducibility matters; omitting `order` gives a valid but not canonically indexed witness. `PracticalWord` supports finite macros and a terminal `End` operation for deterministic explicit-hydrogen completion. See the [specification mapping](SPECIFICATION.md) for the API and operation contracts.

## Edit a form with an extended word

`ExtendedWord` accepts the three core tokens plus `Rem` (remove an isolated nucleus), `Sub` (subtract an unassigned electron), `Del` (delete a connection), `Trf` (transfer electrons) and `Adj` (replace endpoint allocations). Addresses are issued once. Removing a nucleus leaves a gap, and each new `Nuc` receives the next address.

~~~python
from constructive_chemical_space import Con, ExtendedWord, Nuc, Rem

prefix = ExtendedWord([Nuc("H"), Nuc("He"), Rem(-1), Nuc("H")])
word = prefix.append(Con(0, -1, 1, 1))  # -1 resolves to address 2
state = word.replay_state(on_inapplicable="error")
assert state.m == 3 and state.num_nuclei == 2
assert state.resolve_address(1) is None
assert state.resolve_address(-1) is state.resolve_address(2)
assert len(state.form.connections) == 1
assert state.form.num_electrons == 2
~~~

`Trf(p, q, k)` accepts `None` for the unassigned-electron pool at either end. `Adj(i, j, 0, 0)` retains the connection with zero allocation at both endpoints. See the [extended replay rules](SPECIFICATION.md#extended-construction-words-s26).

To follow p-cresol bromination atom by atom, open the [executed reaction notebook](examples/reactions/p_cresol_bromination.ipynb). It replays 35 tokens to build p-cresol and Br₂, then traces 20 edits through eight stages to 2-bromo-4-methylphenol and HBr. At each stage it checks the connections, endpoint allocations and assignment imbalances against the numbered reaction scheme.

## Count and enumerate electron allocations

From the repository root, count all well-formed allocations on a fixed constitution. For water, exchanging the two equivalent hydrogen nuclei identifies some indexed allocations with each other.

~~~python
from constructive_chemical_space import Constitution
from extensions.enumeration import count_distinct_allocations, count_indexed_allocations

water = Constitution.from_indexed(["O", "H", "H"], [(0, 1), (0, 2)], 10)
assert count_indexed_allocations(water) == 19_448
assert count_distinct_allocations(water) == 9_822
~~~

The extension can also enumerate individual allocations with optional Lewis constraints. The fluorescein monoanion example gives 4 distinct forms for the carboxylate tautomer and 10 for the phenolate tautomer under the stated rules. See the [enumeration guide](extensions/README.md) and the [worked fluorescein example](examples/enumeration/README.md).

## Molecular representations and visualization

CCS connection and allocation data are not conventional bond orders. The derived assignment imbalance `q_v = Z(X(v)) - n_v` is **not** automatically a Lewis formal charge or an oxidation state. RDKit conversion (`to_rdkit_mol`, `to_smiles`) is an explicitly non-normative, potentially lossy projection.

`Constitution`, `ElectronAllocation`, `Word`, `ExtendedWord` and `PracticalWord` support `show()`, `to_svg()`, `to_png()` and `save(path)` when visualization dependencies are installed.

~~~python
form.show()                                    # IPython/Jupyter
form.save("water-allocation.svg")
constitution.save("water-constitution.svg")
~~~

Diagrams retain **all nuclei, including H**, and every direct connection by default. Unusual endpoint allocations are labeled beside their own nuclei; group-13–17 residual valence electrons appear as vector dots, and negative assignment imbalances as vector strokes. Layout uses generic RDKit/CoordGen candidates and graph-based ring/cage quality criteria. Crossing-free diagrams are not enforced when this would degrade recognizable 2D chemical shapes. No 3D geometry, stereochemistry or physical electronic state is inferred. Omitting H from a depiction is an explicit **lossy** option.

## Reproducible SI S5 examples

The repository includes **55 individually executed Jupyter notebooks** covering **84 electron-allocation forms**, each containing explicit `Word([Nuc(...), Ele(), Con(...)])` source, actual Replay and tests against the S5 record. Every Form has an output for its Constitution and its electron allocation: **168 genuine saved SVG figures**.

- [Index of all 55 S5 notebooks](examples/s5/NOTEBOOK_INDEX.md)
- [Execution and regeneration instructions](examples/s5/README.md)
- [Source transcription, correction and validation audit](S5_VALIDATION.md)
- [Machine-readable source manifest](examples/s5/data/manifest.json) and [execution provenance](examples/s5/execution_report.json)

The corrected v1.0.0 corpus was re-executed in [GitHub Actions run 38704002752](https://github.com/sugakgroup/constructive-chemical-space/actions/runs/38704002752). The saved notebook outputs and their SHA-256 checksums are preserved in this repository; they have not been fabricated. An optional, **manual read-only** workflow regenerates the full corpus without overwriting the committed notebooks.

## Testing and scope

~~~bash
python -m pytest -q
~~~

The test suite covers S1–S4, replay diagnostics, allocation enumeration, RDKit conversion, visualization, all 84 S5 witnesses and saved-notebook provenance. CI runs S1–S4 core tests with Python **3.10, 3.11, 3.12**, plus the full regression suite on Python 3.11. The corrected v1.0.0 corpus was re-tested in [run 38704002752](https://github.com/sugakgroup/constructive-chemical-space/actions/runs/38704002752).

CCS does not infer the connection graph from physical structure, rank electron-allocation forms, or define stereochemical, conformational, spin or topological identities. The [specification mapping](SPECIFICATION.md) states the supported API and boundaries.

## How to cite

K. Suga, "Defining Chemical Space Constructively", *ChemRxiv* **2026**. DOI: [10.26434/chemrxiv.15011112/v1](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15011112/v1)

## License

MIT. See [LICENSE](LICENSE).
