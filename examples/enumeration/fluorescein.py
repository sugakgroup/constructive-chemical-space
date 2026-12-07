"""Enumerate and verify the two open-ring fluorescein monoanion tautomers."""

from __future__ import annotations

import argparse
from collections import Counter
from collections.abc import Iterator
from itertools import pairwise
import json
from math import comb
from pathlib import Path

from constructive_chemical_space import Connection, Constitution, ElectronAllocation, Nucleus
from extensions.enumeration import (
    count_distinct_allocations,
    count_indexed_allocations,
    deduplicate_allocations,
    enumerate_lewis_allocations,
)


TAUTOMERS = ("carboxylate", "phenolate")
_OXYGEN_WITH_H = {"carboxylate": 22, "phenolate": 24}
_SWAPS = {
    "carboxylate": ((23, 24),),
    "phenolate": (
        (1, 4), (2, 3), (5, 9), (6, 10), (7, 11), (8, 12), (21, 22),
        (25, 28), (26, 29), (27, 30),
    ),
}

Edge = tuple[int, int]
Signature = tuple[int, tuple[Edge, ...]]  # Charged nucleus, double bonds.


def _ring(*indices: int) -> set[Edge]:
    return {(min(i, j), max(i, j)) for i, j in pairwise((*indices, indices[0]))}


def build_constitution(tautomer: str) -> tuple[Constitution, tuple[Nucleus, ...]]:
    """Build the explicit-H graph and a reproducible temporary index order."""
    if tautomer not in TAUTOMERS:
        raise ValueError(f"tautomer must be one of {TAUTOMERS}")

    # Ring memberships follow the open forms in Scheme 1 of McQueen et al.
    # The three xanthene rings share their fusion edges. The pendant benzene
    # ring carries the xanthene and carboxyl substituents at adjacent carbons.
    edges = (
        _ring(0, 1, 2, 20, 3, 4)
        | _ring(1, 5, 6, 7, 8, 2)
        | _ring(4, 9, 10, 11, 12, 3)
        | _ring(13, 14, 15, 16, 17, 18)
        | {(0, 13), (14, 19), (19, 23), (19, 24), (7, 21), (11, 22)}
    )
    carbon_hydrogen_sites = (5, 6, 8, 9, 10, 12, 15, 16, 17, 18)
    edges.update(zip(carbon_hydrogen_sites, range(25, 35)))
    edges.add((_OXYGEN_WITH_H[tautomer], 35))
    order = tuple(Nucleus(symbol) for symbol in ("C",) * 20 + ("O",) * 5 + ("H",) * 11)
    electrons = sum(n.identity.atomic_number for n in order) + 1
    return Constitution(order, (Connection(order[i], order[j]) for i, j in edges), electrons), order


def lewis_allocations(
    constitution: Constitution, *, distinct: bool = False,
) -> Iterator[ElectronAllocation]:
    """Apply the example's common constraints to either tautomer."""
    return enumerate_lewis_allocations(
        constitution,
        preserve_core=True,
        bond_orders=(1, 2),
        formal_charges={"H": (0,), "C": (0, -1), "O": (0, -1)},
        charged_atoms=(1, 1),
        unassigned_electrons=(0, 0),
        distinct=distinct,
    )


def _matching_signatures(identities: tuple[str, ...], edges: set[Edge]) -> set[Signature]:
    """Independently find Lewis forms by matching the double-bond endpoints."""
    neighbors = [set() for _ in identities]
    for i, j in edges:
        neighbors[i].add(j)
        neighbors[j].add(i)

    def perfect_matchings(required: set[int]) -> Iterator[tuple[Edge, ...]]:
        if not required:
            yield ()
            return
        i = min(required)
        for j in sorted(neighbors[i] & required):
            for rest in perfect_matchings(required - {i, j}):
                yield ((i, j), *rest)

    neutral_valence = {"C": 4, "O": 2, "H": 1}
    signatures = set()
    for negative, identity in enumerate(identities):
        if identity not in {"C", "O"}:
            continue
        extra_bonds = [
            neutral_valence[symbol] - len(neighbors[i]) - (i == negative)
            for i, symbol in enumerate(identities)
        ]
        if all(extra in (0, 1) for extra in extra_bonds):
            required = {i for i, extra in enumerate(extra_bonds) if extra}
            signatures.update((negative, matching) for matching in perfect_matchings(required))
    return signatures


def _verify_and_describe(
    form: ElectronAllocation,
    constitution: Constitution,
    order: tuple[Nucleus, ...],
    indices: dict[Nucleus, int],
) -> tuple[Signature, dict]:
    if (form.nuclei != constitution.nuclei or form.connections != constitution.connections
            or form.num_electrons != constitution.num_electrons or form.num_unassigned_electrons):
        raise RuntimeError("Allocation does not have the input constitution and electron budget")

    bonds = []
    bond_sums = [0] * len(order)
    for connection in form.allocated_connections:
        i, j = sorted((indices[connection.endpoint1], indices[connection.endpoint2]))
        ai, aj = (connection.allocation_for(order[index]) for index in (i, j))
        if (ai, aj) not in {(1, 1), (2, 2)}:
            raise RuntimeError("Expected equal endpoint allocations of 1 or 2")
        bonds.append((i, j, ai, aj))
        bond_sums[i] += ai
        bond_sums[j] += aj
    bonds.sort()

    negative_sites = []
    assigned = [form.assigned_electrons(nucleus) for nucleus in order]
    for i, nucleus in enumerate(order):
        hydrogen = nucleus.identity.atomic_number == 1
        core, shell = (0, 2) if hydrogen else (2, 8)
        nonbonding = assigned[i] - bond_sums[i] - core
        if nonbonding < 0 or nonbonding % 2 or nonbonding + 2 * bond_sums[i] != shell:
            raise RuntimeError(f"Invalid core, closed-shell, or shell occupancy at nucleus {i}")
        # Lewis FC = valence electrons - nonbonding valence electrons - bond orders.
        charge = nucleus.identity.atomic_number - core - nonbonding - bond_sums[i]
        if charge == -1 and not hydrogen:
            negative_sites.append(i)
        elif charge != 0:
            raise RuntimeError(f"Disallowed formal charge {charge} at nucleus {i}")
    if len(negative_sites) != 1:
        raise RuntimeError("Exactly one carbon or oxygen nucleus must carry charge -1")

    word = form.to_word(order=order)
    replay = word.replay_state()
    if replay.form.to_word(order=replay.address_table).tokens != word.tokens:
        raise RuntimeError("Word Replay failed to reproduce the full allocation at the same indices")

    negative, = negative_sites
    doubles = tuple((i, j) for i, j, ai, _ in bonds if ai == 2)
    signature = negative, doubles
    return signature, {
        "negative_formal_charge": {"index": negative, "element": order[negative].identity.label},
        "double_bonds": doubles,
        "electron_allocation": {
            "identities": [n.identity.label for n in order],
            "assigned_electrons": assigned,
            "allocated_connections": bonds,
            "num_unassigned_electrons": form.num_unassigned_electrons,
        },
        "construction_word": repr(word),
        "replay_matches": True,
    }


def _verify_example(
    tautomer: str,
) -> tuple[dict, list[tuple[ElectronAllocation, dict]], tuple[Nucleus, ...]]:
    constitution, order = build_constitution(tautomer)
    identities = tuple(n.identity.label for n in order)
    indices = {n: i for i, n in enumerate(order)}
    edges = {
        tuple(sorted((indices[c.endpoint1], indices[c.endpoint2])))
        for c in constitution.connections
    }
    if (Counter(identities) != {"C": 20, "H": 11, "O": 5} or len(edges) != 39
            or constitution.num_electrons != 172 or constitution.total_charge != -1):
        raise RuntimeError(f"Unexpected formula, connection count, or charge for {tautomer}")

    swap = dict(_SWAPS[tautomer])
    swap.update((j, i) for i, j in _SWAPS[tautomer])
    permutation = tuple(swap.get(i, i) for i in range(len(order)))
    permuted_edges = {edge: tuple(sorted(permutation[i] for i in edge)) for edge in edges}
    if (tuple(identities[i] for i in permutation) != identities
            or set(permuted_edges.values()) != edges):
        raise RuntimeError(f"Incorrect constitutional symmetry for {tautomer}")

    # Count fixed allocations directly for this two-element symmetry group.
    electrons = constitution.num_electrons
    slots = len(order) + 2 * len(edges) + 1
    fixed_edges = sum(i not in swap and j not in swap for i, j in edges)
    singles = len(order) - len(swap) + 1 + 2 * fixed_edges
    pairs = (slots - singles) // 2
    indexed = comb(electrons + slots - 1, slots - 1)
    symmetry_fixed = sum(
        comb(k + pairs - 1, pairs - 1) * comb(electrons - 2 * k + singles - 1, singles - 1)
        for k in range(electrons // 2 + 1)
    )
    counts = count_indexed_allocations(constitution), count_distinct_allocations(constitution)
    reference_counts = indexed, (indexed + symmetry_fixed) // 2
    if counts != reference_counts:
        raise RuntimeError(
            f"Unrestricted counts for {tautomer} disagree with the symmetry check. "
            f"Calculated: {counts}. Expected from symmetry: {reference_counts}."
        )

    expected = _matching_signatures(identities, edges)
    forms = {}
    for form in lewis_allocations(constitution):
        signature, record = _verify_and_describe(form, constitution, order, indices)
        if signature in forms:
            raise RuntimeError(f"Duplicate indexed form for {tautomer}: {signature}")
        forms[signature] = form, record
    if forms.keys() != expected:
        raise RuntimeError(
            f"Lewis enumeration disagrees with matching for {tautomer}. "
            f"Missing: {sorted(expected - forms.keys())}. Extra: {sorted(forms.keys() - expected)}."
        )

    expected_distinct = set()
    for site, doubles in expected:
        image = permutation[site], tuple(sorted(permuted_edges[edge] for edge in doubles))
        expected_distinct.add(min((site, doubles), image))
    sorted_forms = [forms[key] for key in sorted(forms)]
    representatives = list(deduplicate_allocations(form for form, _ in sorted_forms))
    representative_ids = {id(form) for form in representatives}
    actual_distinct = {key for key, (form, _) in forms.items() if id(form) in representative_ids}
    if actual_distinct != expected_distinct:
        raise RuntimeError(
            f"CCS deduplication disagrees with symmetry orbits for {tautomer}. "
            f"Missing: {sorted(expected_distinct - actual_distinct)}. "
            f"Extra: {sorted(actual_distinct - expected_distinct)}."
        )

    distinct = [(form, record) for form, record in sorted_forms if id(form) in representative_ids]
    summary = {
        "unrestricted_indexed": counts[0],
        "unrestricted_distinct": counts[1],
        "lewis_indexed": len(forms),
        "lewis_distinct": len(distinct),
        "forms": [record for _, record in sorted_forms],
    }
    return summary, distinct, order


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("build/fluorescein"))
    parser.add_argument("--no-draw", action="store_true", help="Write only the verification report")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    report = {}
    gallery = []
    for tautomer in TAUTOMERS:
        summary, distinct, order = _verify_example(tautomer)
        report[tautomer] = summary
        gallery.append(f"<h2>{tautomer.capitalize()}</h2>")
        for number, (form, record) in enumerate(distinct, 1):
            record["distinct_representative"] = number
            if args.no_draw:
                continue
            filename = f"{tautomer}-{number:02d}.svg"
            form.save(args.output_dir / filename, order=order, show_indices=True, show_total_charge=True)
            record["svg"] = filename
            charge = record["negative_formal_charge"]
            label = f"{tautomer.capitalize()} {number} — {charge['element']}{charge['index']} (−1)"
            gallery.append(
                f'<figure><figcaption>{label}</figcaption>'
                f'<a href="{filename}"><img src="{filename}" alt="{label}"></a></figure>'
            )
        print(tautomer.capitalize())
        print(f"  Unrestricted indexed  {summary['unrestricted_indexed']}")
        print(f"  Unrestricted distinct {summary['unrestricted_distinct']}")
        print(f"  Lewis indexed         {summary['lewis_indexed']}")
        print(f"  Lewis distinct        {summary['lewis_distinct']}")

    report_path = args.output_dir / "report.json"
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Verified forms and construction words in {report_path}")
    if not args.no_draw:
        gallery_path = args.output_dir / "index.html"
        gallery_path.write_text(
            '<!doctype html>\n<html lang="en"><meta charset="utf-8">\n'
            '<title>Fluorescein monoanion CCS allocations</title>\n'
            '<style>body{font-family:system-ui,sans-serif;margin:2rem}'
            'figure{display:inline-block;width:min(100%, 30rem);margin:0 1rem 1rem 0;vertical-align:top}'
            'img{width:100%;border:1px solid #bbb}</style>\n'
            '<h1>Fluorescein monoanion CCS allocations</h1>\n'
            '<p><a href="report.json">Verification report and complete indexed forms</a></p>\n'
            + "\n".join(gallery) + "\n</html>\n",
            encoding="utf-8",
        )
        print(f"Distinct forms in {gallery_path}")


if __name__ == "__main__":
    main()
