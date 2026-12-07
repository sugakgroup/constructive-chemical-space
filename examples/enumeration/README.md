# Fluorescein monoanion enumeration

Run from the repository root. The `visualization` extra provides the optional
dependencies for CCS SVG export.

```console
python -m pip install -e ".[visualization]"
python -m examples.enumeration.fluorescein
```

Open `build/fluorescein/index.html` in a browser for the 14 distinct CCS drawings.
Click a drawing to open the full-size SVG. The drawings show all H nuclei and
use the same zero-based indices as `build/fluorescein/report.json`. The JSON
contains the four exact counts for each tautomer and all indexed Lewis forms.
Each form includes its negative charge site, double bonds, complete arguments
for `ElectronAllocation.from_indexed(...)`, construction word, and Replay
verification. The record for each distinct representative also gives its SVG
filename. The CLI prints the four counts for each tautomer.

Use `--output-dir PATH` to choose another destination. For counting and
verification without exporting SVG, install the base package and pass
`--no-draw`.

```console
python -m pip install -e .
python -m examples.enumeration.fluorescein --no-draw
```

## Constitutions and Lewis constraints

The two open-ring graphs have composition C₂₀H₁₁O₅⁻ and 172 electrons
(`20 × 6 + 11 × 1 + 5 × 8 + 1`). Each graph contains the same 25 heavy nuclei
and 39 direct connections when H is included. Ten H nuclei are bonded to C in
both graphs. For carboxylate the 11th H is attached to a xanthene oxygen
(index 22). For phenolate it is on a carboxyl oxygen (index 24). The connectivity
is transcribed from the two monoanion tautomers in Scheme 1. [McQueen et al.,
*On the Intrinsic Photophysics of Fluorescein*](https://doi.org/10.1002/anie.201004366)

- Keep the C and O 1s² cores and use an octet for C and O and a duet for H.
- Require equal bond-end allocations of `(1, 1)` or `(2, 2)` and even valence
  nonbonding counts.
- Allow formal charge −1 on exactly one C or O and require neutral charges
  elsewhere. Set the number of unassigned electrons to zero.

For equal endpoint allocations, the conventional formal-charge calculation
agrees with CCS assignment imbalance. The example calculates Lewis formal
charge from valence, nonbonding electrons, and bond orders while verifying the
returned allocations.

## Counts and cross-checks

| Tautomer | Unrestricted indexed | Lewis indexed | Lewis distinct |
| --- | ---: | ---: | ---: |
| Carboxylate | $\binom{286}{114}$ | 8 | 4 |
| Phenolate | $\binom{286}{114}$ | 20 | 10 |

Each unrestricted space has 115 destinations for electrons. Its exact
distinct count is in the report. Each constitution admits one nonidentity
symmetry. The pendant ring has different substituents at adjacent positions,
fixing their attachment sites and the remaining pendant carbons. The xanthene
halves can be interchanged only with matching H attachments, and the two
carboxyl oxygens can be interchanged only if neither is bonded to H. The
remaining H nuclei are fixed by their parent sites. Thus the carboxylate
symmetry exchanges the carboxyl oxygens, and the phenolate symmetry exchanges
the xanthene halves. On electron destinations the first symmetry has 109 fixed
slots and 3 pairs, and the second has 47 fixed slots and 34 pairs. The example
independently checks the unrestricted counts using these involutions and the
number of ways to divide electrons between fixed slots and paired slots.

The example independently determines the Lewis solutions by identifying the
nuclei requiring a second bond for each proposed charge site and finding all
perfect matchings on those nuclei. It compares those indexed solutions to the
enumerator, then compares the symmetry orbits with CCS intrinsic deduplication.
The carboxylate solutions have their negative site on a carboxyl oxygen. The
phenolate solutions include negative sites on xanthene oxygens and on xanthene
carbons. The two phenolate benzene bond alternations and the different
xanthene arrangements are retained when no nucleus renumbering equates them.

Formal CCS well-formedness, compliance with the chosen Lewis rules, and
physical realizability are three different concepts. These counts describe
formal allocations within each fixed constitution and provide no energies,
relative weights, or population predictions for the individual forms.
