# Counting and enumerating CCS electron allocations

Run the extension from the repository root with Python 3.10 or later and CCS installed, for example with `python -m pip install -e .`. The enumeration extension uses only CCS and the Python standard library. The [fluorescein example](../examples/enumeration/README.md) explains how to enable the optional drawing dependencies.

## Count all forms

```python
from constructive_chemical_space import Constitution
from extensions.enumeration import (
    count_distinct_allocations,
    count_indexed_allocations,
)

water = Constitution.from_indexed(["O", "H", "H"], [(0, 1), (0, 2)], 10)
assert count_indexed_allocations(water) == 19_448
assert count_distinct_allocations(water) == 9_822
```

Both counts include every well-formed allocation over the constitution and return exact Python integers.

- `count_indexed_allocations(constitution)` treats the nuclei as distinct carrier elements. There are `k = |V| + 2|S| + 1` slots for residual electrons, oriented connection endpoints, and unassigned electrons. A nonnegative allocation to these slots determines the assigned count at each nucleus by adding its residual and its incident endpoint allocations. The slots sum to `N_e`, so stars and bars gives `comb(N_e + k - 1, k - 1)`. This includes the case of zero nuclei, where every electron goes into the single unassigned slot.
- `count_distinct_allocations(constitution)` counts orbits under automorphisms of the direct-connection graph that preserve element and isotope labels. An automorphism permutes the residual slots and each oriented endpoint slot, and fixes the unassigned slot. An allocation fixed by that automorphism is constant on each slot cycle. For cycle lengths `l_1, ..., l_m`, its fixed allocations are counted by the coefficient of `x**N_e` in `∏ (1 - x**l_i)**(-1)`. Burnside's lemma averages these fixed counts over the group. The extension accounts for isolated nuclei separately. For `m` isolated nuclei of one nuclear identity, sorting their residual counts and taking successive differences gives one weighted slot for each weight from 1 through `m`. These factors account for their orbits without traversing the permutations of the isolated nuclei. The rest of the group is traversed in full. For water, exchanging the two H nuclei induces three length-two cycles and two fixed slots, which fixes 196 indexed forms. The orbit count is `(19_448 + 196) // 2`.

## Enumerate with optional CCS constraints

```python
from extensions.enumeration import enumerate_allocations

only_unassigned = next(enumerate_allocations(
    water,
    assigned_electrons=(0, 0),
    endpoint_allocations={0},
    unassigned_electrons=(10, 10),
    residual_electrons=(0, 0),
))
assert only_unassigned.to_constitution() == water
assert only_unassigned.to_word().replay() == only_unassigned
```

`enumerate_allocations(constitution, ...)` yields CCS `ElectronAllocation` objects using the input nuclei. Every direct connection is retained, including a connection with endpoint allocations `(0, 0)`. The optional constraints are:

| Keyword | Meaning |
| --- | --- |
| `assigned_electrons` | An inclusive `(minimum, maximum)` for the total assigned to a nucleus, or a mapping from input `Nucleus` objects to such bounds. |
| `endpoint_allocations` | An iterable of allowed nonnegative integers for every endpoint, or a mapping from `(nucleus, neighbor)` to allowed values for the endpoint at `nucleus`. The reverse pair describes the other endpoint. |
| `unassigned_electrons` | Inclusive bounds on the one unassigned slot. |
| `residual_electrons` | Inclusive bounds, or a mapping from input nuclei to bounds, on the assigned count remaining after subtracting the incident endpoint allocations. |

Each constraint defaults to unrestricted. A maximum of `None` also leaves the upper end unrestricted, subject to the total budget. Unspecified mapping keys retain the default.

## Enumerate equal-allocation Lewis forms

```python
from extensions.enumeration import enumerate_lewis_allocations

water_forms = list(enumerate_lewis_allocations(
    water, bond_orders=(1, 2), charged_atoms=(0, 0), distinct=True,
))
assert len(water_forms) == 1
```

`enumerate_lewis_allocations(constitution, ...)` searches over equal endpoint allocations `(b, b)` for each edge. Let `B` be the sum of incident bond orders at a nucleus, `c` its retained core electrons, and `L` its nonbonding valence electrons. The model requires `L` to be nonnegative and even. The local valence-shell count is `L + 2*B`, and the nucleus is assigned `c + L + B` electrons. With equal allocations, conventional Lewis bookkeeping assigns half the bonding electrons to each nucleus, giving the same value as the CCS assignment imbalance `Z - (c + L + B)` when the conventional core is retained. This equality relies on equal endpoint allocations. The unrestricted CCS model also admits asymmetric allocations.

| Keyword | Default and interpretation |
| --- | --- |
| `preserve_core` | `True`, retaining zero core electrons for H and two for C, N and O. With `False`, the retained core count is zero, so all residual electrons participate in the shell and pairing rules. |
| `shell_electrons` | H has a duet and C, N and O have octets. A mapping keyed by element symbol or input `Nucleus` can replace the target or disable it with `None`. |
| `bond_orders` | `(1, 2, 3)`. Positive integer equal allocations applied to the fixed graph. |
| `formal_charges` | Each nucleus is neutral by default. A mapping keyed by element symbol or input `Nucleus` supplies iterables of allowed integer charges. |
| `charged_atoms` | Inclusive bounds on the number of nuclei with nonzero formal charge. The default allows any number. |
| `unassigned_electrons` | `(0, 0)`. Use different inclusive bounds to admit unassigned electrons. |

For shell and charge mappings, a per-nucleus rule takes precedence over the element rule. Isotopes share the defaults for their element. The Lewis model supports H, C, N and O, including their isotopes. Unrestricted CCS counts and enumeration also accept other CCS nuclear identities.

## Distinct enumeration and limits

Both enumerators default to `distinct=False`. With `distinct=True`, they retain the first satisfying form in each intrinsic class. Constraints referring to particular carrier nuclei apply before identifying equivalent results. `deduplicate_allocations(forms)` can also filter an existing iterable, including forms built with different carrier objects. It uses CCS `ElectronAllocation` equality or, for a shared carrier with a small automorphism group, compares complete allocation orbits directly.

Both enumerators accept a nonnegative `limit`. If another eligible result exists after the limit has been reached, advancing the iterator raises `EnumerationLimitExceeded`. Exhausting an iterator without this exception establishes that all eligible results were yielded. Results already yielded before the exception remain usable as a partial enumeration. The order of representatives can depend on the temporary nuclear ordering.

The `ElectronAllocation` constructor validates well-formedness. Enumerators conserve the total electron count and preserve the input connection set. The tests and example check the constitution quotient, electron budget, and successful construction-word Replay. Call `form.to_word(order=...).replay()` to verify an individual result, optionally supplying the input nuclei in a chosen display order.

## Computational scope

- The indexed count evaluates a single binomial coefficient without generating allocations.
- Distinct counting uses exact graph automorphisms. The search can be expensive on graphs with large symmetry groups, including collections of many identical connected components. For a cycle signature requiring the coefficient recurrence, a length-`N_e + 1` coefficient array takes linear space and the recurrence uses at most `O(k * N_e)` integer updates. Exact arithmetic also grows with the bit length of the counts.
- Generic enumeration can produce as many forms as the indexed count. The Lewis search prunes using local bond-order and electron-budget constraints and searches the bond orders of the supplied edges. Both iterators can still take exponential time. Distinct enumeration retains earlier representatives for equality checks, and a yield limit bounds only the number of returned forms.

CCS well-formedness, compliance with a chosen Lewis policy, and physical realizability are separate criteria. The extension checks the first two according to the selected API. Physical stability, spin state, geometry and energetic ranking are outside this model.
