"""Exact enumeration and optional Lewis constraints on CCS allocations."""

from collections import Counter
from itertools import product
from math import comb

import pytest

from constructive_chemical_space import Connection, Constitution, ElectronAllocation, Nucleus
from examples.enumeration.fluorescein import build_constitution, lewis_allocations
from extensions.enumeration import (
    EnumerationLimitExceeded,
    count_distinct_allocations,
    count_indexed_allocations,
    deduplicate_allocations,
    enumerate_allocations,
    enumerate_lewis_allocations,
)


def _assert_valid_replay(form, constitution, order):
    assert isinstance(form, ElectronAllocation)
    assert form.nuclei == constitution.nuclei
    assert form.connections == constitution.connections
    assert form.num_electrons == constitution.num_electrons
    quotient = form.to_constitution()
    assert quotient.nuclei == constitution.nuclei
    assert quotient.connections == constitution.connections
    assert quotient.num_electrons == constitution.num_electrons
    assert form.num_electrons == (
        sum(form.residual_electrons(nucleus) for nucleus in order)
        + sum(edge.allocation1 + edge.allocation2 for edge in form.allocated_connections)
        + form.num_unassigned_electrons
    )
    assert all(form.residual_electrons(nucleus) >= 0 for nucleus in order)
    replay = form.to_word(order=order).replay_state()
    assert len(replay.address_table) == len(order)
    assert len(replay.form.allocated_connections) == len(form.allocated_connections)
    assert replay.form.num_unassigned_electrons == form.num_unassigned_electrons
    for nucleus, rebuilt in zip(order, replay.address_table):
        assert rebuilt.identity == nucleus.identity
        assert replay.form.assigned_electrons(rebuilt) == form.assigned_electrons(nucleus)
    rebuilt_by_original = dict(zip(order, replay.address_table))
    for edge in form.allocated_connections:
        left = rebuilt_by_original[edge.endpoint1]
        right = rebuilt_by_original[edge.endpoint2]
        rebuilt_edge = replay.form.allocation_on(left, right)
        assert rebuilt_edge is not None
        assert rebuilt_edge.allocation_for(left) == edge.allocation1
        assert rebuilt_edge.allocation_for(right) == edge.allocation2


@pytest.mark.parametrize("num_electrons", [0, 3], ids=["empty", "electrons-only"])
def test_empty_carrier_has_just_the_all_unassigned_form(num_electrons):
    constitution = Constitution((), num_electrons=num_electrons)
    assert count_indexed_allocations(constitution) == 1
    assert count_distinct_allocations(constitution) == 1
    form, = enumerate_allocations(constitution, distinct=True)
    assert form.num_unassigned_electrons == num_electrons
    _assert_valid_replay(form, constitution, ())
    lewis_forms = list(enumerate_lewis_allocations(constitution))
    assert lewis_forms == ([form] if num_electrons == 0 else [])


@pytest.mark.parametrize(
    ("identities", "edges", "electrons", "intrinsic"),
    [
        (("H", "H"), ((0, 1),), 2, 9),
        (("H", "2H"), ((0, 1),), 2, 15),
        (("O", "H", "H"), ((0, 1), (0, 2)), 1, 5),
        (("H", "H", "H"), ((0, 1), (1, 2), (0, 2)), 2, 13),
        (("H", "H", "H", "H"), (), 2, 4),
        (("H", "H"), ((0, 1),), 0, 1),
    ],
    ids=["H2", "HD", "water-carrier", "triangle", "isolated", "zero-electron-edge"],
)
def test_small_form_spaces_match_brute_force_and_burnside(identities, edges, electrons, intrinsic):
    order = tuple(Nucleus(identity) for identity in identities)
    constitution = Constitution(order, (Connection(order[i], order[j]) for i, j in edges), electrons)
    slots = len(order) + 2 * len(edges) + 1
    expected = {
        values for values in product(range(electrons + 1), repeat=slots) if sum(values) == electrons
    }
    indexed = list(enumerate_allocations(constitution))
    signatures = set()
    for form in indexed:
        _assert_valid_replay(form, constitution, order)
        endpoint_values = [
            form.allocation_on(order[i], order[j]).allocation_for(order[k])
            for i, j in edges
            for k in (i, j)
        ]
        signatures.add((
            *(form.residual_electrons(nucleus) for nucleus in order),
            *endpoint_values,
            form.num_unassigned_electrons,
        ))
    assert signatures == expected
    assert len(indexed) == len(expected) == count_indexed_allocations(constitution)
    assert len(expected) == comb(electrons + slots - 1, slots - 1)
    unique = list(deduplicate_allocations(indexed))
    distinct = list(enumerate_allocations(constitution, distinct=True))
    assert len(unique) == len(distinct) == count_distinct_allocations(constitution) == intrinsic
    assert all(form in unique for form in distinct)


def test_water_exact_unconstrained_counts_and_closed_shell_structure():
    constitution = Constitution.from_indexed(["O", "H", "H"], [(0, 1), (0, 2)], 10)
    assert count_indexed_allocations(constitution) == 19_448
    assert count_distinct_allocations(constitution) == 9_822
    form, = enumerate_lewis_allocations(constitution, distinct=True)
    assert form.num_unassigned_electrons == 0
    assert {(edge.allocation1, edge.allocation2) for edge in form.allocated_connections} == {(1, 1)}
    oxygen = next(nucleus for nucleus in form.nuclei if nucleus.identity.symbol == "O")
    assert form.residual_electrons(oxygen) == 6
    assert all(form.assignment_imbalance(nucleus) == 0 for nucleus in form.nuclei)
    _assert_valid_replay(form, constitution, tuple(constitution.nuclei))


def test_counts_ignore_temporary_numbering_and_preserve_isotope_labels():
    original = Constitution.from_indexed(["O", "H", "2H", "H"], [(0, 1), (0, 2), (0, 3)], 5)
    renumbered = Constitution.from_indexed(["H", "2H", "H", "O"], [(3, 0), (1, 3), (3, 2)], 5)
    assert original == renumbered
    assert count_indexed_allocations(original) == count_indexed_allocations(renumbered)
    assert count_distinct_allocations(original) == count_distinct_allocations(renumbered)
    assert count_distinct_allocations(original) < count_indexed_allocations(original)
    isotope_asymmetry = Constitution.from_indexed(["O", "H", "2H", "3H"], [(0, 1), (0, 2), (0, 3)], 5)
    assert count_distinct_allocations(isotope_asymmetry) == count_indexed_allocations(isotope_asymmetry)


def test_indexed_count_uses_arbitrary_precision():
    electrons = 10**35
    constitution = Constitution.from_indexed(["H", "H"], [(0, 1)], electrons)
    count = count_indexed_allocations(constitution)
    assert isinstance(count, int)
    assert count == comb(electrons + 4, 4)


def test_generic_ranges_and_oriented_endpoint_constraints_apply_before_quotienting():
    left, right = Nucleus("H"), Nucleus("H")
    constitution = Constitution([left, right], [Connection(right, left)], 3)
    results = []
    for source, target in ((left, right), (right, left)):
        form, = enumerate_allocations(
            constitution,
            assigned_electrons={source: (2, 2), target: (0, 0)},
            endpoint_allocations={(source, target): {1}, (target, source): {0}},
            unassigned_electrons=(1, 1),
            residual_electrons={source: (1, None), target: (0, 0)},
            distinct=True,
        )
        edge = form.allocation_on(source, target)
        assert edge.allocation_for(source) == 1
        assert edge.allocation_for(target) == 0
        assert form.residual_electrons(source) == 1
        results.append(form)
    assert results[0] == results[1]
    assert list(enumerate_allocations(
        constitution, assigned_electrons=(0, 0), endpoint_allocations={1},
    )) == []


def test_deduplication_keeps_zero_allocation_connection_and_first_representative():
    first = ElectronAllocation.from_indexed(["H", "2H"], [1, 0], [(0, 1, 0, 0)])
    renumbered = ElectronAllocation.from_indexed(["2H", "H"], [0, 1], [(0, 1, 0, 0)])
    disconnected = ElectronAllocation.from_indexed(["H", "2H"], [1, 0])
    representatives = list(deduplicate_allocations(iter([first, renumbered, disconnected])))
    assert len(representatives) == 2
    assert representatives[0] is first
    assert representatives[1] is disconnected


def test_benzene_enumerates_two_kekule_matchings_and_one_intrinsic_form():
    carbon = tuple(Nucleus("C") for _ in range(6))
    hydrogens = tuple(Nucleus("H") for _ in carbon)
    cycle = tuple(Connection(nucleus, carbon[(i + 1) % 6]) for i, nucleus in enumerate(carbon))
    attachments = tuple(Connection(c, h) for c, h in zip(carbon, hydrogens))
    constitution = Constitution(carbon + hydrogens, cycle + attachments, 42)
    forms = list(enumerate_lewis_allocations(constitution, bond_orders=(1, 2)))
    matchings = {
        tuple(
            i for i, edge in enumerate(cycle)
            if form.allocation_on(edge.endpoint1, edge.endpoint2).allocation1 == 2
        )
        for form in forms
    }
    assert len(forms) == 2
    assert matchings == {(0, 2, 4), (1, 3, 5)}
    assert len(list(enumerate_lewis_allocations(constitution, distinct=True))) == 1
    assert list(enumerate_lewis_allocations(constitution, bond_orders=(1,))) == []
    for form in forms:
        _assert_valid_replay(form, constitution, carbon + hydrogens)


def test_lewis_shell_core_charge_and_unassigned_options():
    oxygen, hydrogen = Nucleus("O"), Nucleus("H")
    hydroxide = Constitution([oxygen, hydrogen], [Connection(oxygen, hydrogen)], 10)
    assert list(enumerate_lewis_allocations(hydroxide)) == []
    form, = enumerate_lewis_allocations(hydroxide, formal_charges={"O": {0}, oxygen: {-1}}, charged_atoms=(1, 1))
    assert form.assignment_imbalance(oxygen) == -1
    assert form.assignment_imbalance(hydrogen) == 0
    assert form.residual_electrons(oxygen) == 8
    assert list(enumerate_lewis_allocations(hydroxide, formal_charges={"O": {-1}}, charged_atoms=(0, 0))) == []

    isolated = Constitution([oxygen], num_electrons=8)
    assert list(enumerate_lewis_allocations(isolated)) == []
    core_retained, = enumerate_lewis_allocations(isolated, shell_electrons={oxygen: 6})
    assert list(enumerate_lewis_allocations(isolated, preserve_core=False)) == [core_retained]

    hydrogen_pair = Constitution.from_indexed(["H", "H"], [(0, 1)], 3)
    assert list(enumerate_lewis_allocations(hydrogen_pair)) == []
    form, = enumerate_lewis_allocations(hydrogen_pair, unassigned_electrons=(1, 1))
    assert form.num_unassigned_electrons == 1
    assert sum(form.assignment_imbalance(nucleus) for nucleus in form.nuclei) == 0
    assert hydrogen_pair.total_charge == -1


def test_ammonium_uses_the_nitrogen_octet_and_positive_formal_charge():
    nitrogen = Nucleus("15N")
    hydrogens = tuple(Nucleus("H") for _ in range(4))
    order = (nitrogen, *hydrogens)
    constitution = Constitution(order, [Connection(nitrogen, h) for h in hydrogens], 10)
    form, = enumerate_lewis_allocations(constitution, formal_charges={"N": {1}})
    assert form.assignment_imbalance(nitrogen) == 1
    assert form.residual_electrons(nitrogen) == 2
    assert form.allocated_sum(nitrogen) == 4
    _assert_valid_replay(form, constitution, order)


@pytest.mark.parametrize("enumerator", [enumerate_allocations, enumerate_lewis_allocations])
def test_enumeration_limit_signals_a_qualifying_extra_form(enumerator):
    constitution = Constitution.from_indexed(["H", "H"], [(0, 1)], 2)
    iterator = enumerator(constitution, limit=0)
    assert iter(iterator) is iterator
    with pytest.raises(EnumerationLimitExceeded):
        next(iterator)
    expected_count = len(list(enumerator(constitution)))
    assert len(list(enumerator(constitution, limit=expected_count))) == expected_count


def test_distinct_enumeration_limit_counts_only_representatives():
    constitution = Constitution.from_indexed(["H", "H"], [(0, 1)], 2)
    assert len(list(enumerate_allocations(constitution, distinct=True, limit=9))) == 9
    iterator = enumerate_allocations(constitution, distinct=True, limit=1)
    assert isinstance(next(iterator), ElectronAllocation)
    with pytest.raises(EnumerationLimitExceeded):
        next(iterator)


@pytest.mark.parametrize(
    ("tautomer", "swaps", "indexed_charges", "distinct_count"),
    [
        ("carboxylate", ((23, 24),), {"O": 8}, 4),
        (
            "phenolate",
            ((1, 4), (2, 3), (5, 9), (6, 10), (7, 11), (8, 12), (21, 22), (25, 28), (26, 29), (27, 30)),
            {"C": 12, "O": 8},
            10,
        ),
    ],
)
def test_fluorescein_counts_shells_and_replay(
    tautomer, swaps, indexed_charges, distinct_count,
):
    constitution, order = build_constitution(tautomer)
    assert Counter(nucleus.identity.symbol for nucleus in order) == {"C": 20, "H": 11, "O": 5}
    assert len(constitution.connections) == 39
    assert constitution.num_electrons == 172
    assert constitution.total_charge == -1
    assert all(constitution.degree(nucleus) == 1 for nucleus in order if nucleus.identity.symbol == "H")

    swap = {nucleus: nucleus for nucleus in order}
    for i, j in swaps:
        assert order[i].identity == order[j].identity
        swap[order[i]], swap[order[j]] = order[j], order[i]
    assert {
        Connection(swap[edge.endpoint1], swap[edge.endpoint2])
        for edge in constitution.connections
    } == constitution.connections
    fixed_nuclei = {nucleus for nucleus in order if swap[nucleus] is nucleus}
    fixed_slots = 1 + len(fixed_nuclei) + 2 * sum(
        edge.endpoints <= fixed_nuclei for edge in constitution.connections
    )
    paired_slots = (115 - fixed_slots) // 2
    indexed_count = comb(172 + 114, 114)
    # Each tautomer has one nonidentity involution. A paired slot spends two
    # electrons at a time, while fixed slots take any remaining electrons.
    fixed_count = sum(
        comb(pairs + paired_slots - 1, paired_slots - 1)
        * comb(172 - 2 * pairs + fixed_slots - 1, fixed_slots - 1)
        for pairs in range(87)
    )
    assert count_indexed_allocations(constitution) == indexed_count
    assert count_distinct_allocations(constitution) == (indexed_count + fixed_count) // 2

    indexed = list(lewis_allocations(constitution))
    distinct = list(lewis_allocations(constitution, distinct=True))
    assert len(indexed) == sum(indexed_charges.values())
    assert len(distinct) == distinct_count

    addresses = {nucleus: i for i, nucleus in enumerate(order)}
    swapped_addresses = {nucleus: addresses[swap[nucleus]] for nucleus in order}

    def orbit(form):
        double_bonds = [edge for edge in form.allocated_connections if edge.allocation1 == 2]
        negative, = (nucleus for nucleus in order if form.assignment_imbalance(nucleus) == -1)
        return frozenset(
            (
                index[negative],
                frozenset(frozenset((index[edge.endpoint1], index[edge.endpoint2])) for edge in double_bonds),
            )
            for index in (addresses, swapped_addresses)
        )

    assert len({orbit(form) for form in distinct}) == distinct_count
    assert {orbit(form) for form in distinct} == {orbit(form) for form in indexed}
    assert len(list(deduplicate_allocations(indexed))) == distinct_count

    charges = Counter()
    for form in indexed:
        assert form.num_unassigned_electrons == 0
        assert sum(edge.allocation1 == edge.allocation2 == 2 for edge in form.allocated_connections) == 11
        assert all(edge.allocation1 == edge.allocation2 in (1, 2) for edge in form.allocated_connections)
        charged = []
        for nucleus in order:
            is_hydrogen = nucleus.identity.symbol == "H"
            core = 0 if is_hydrogen else 2
            valence_residual = form.residual_electrons(nucleus) - core
            bond_order = form.allocated_sum(nucleus)
            assert valence_residual >= 0 and valence_residual % 2 == 0
            assert valence_residual + 2 * bond_order == (2 if is_hydrogen else 8)
            charge = nucleus.identity.atomic_number - core - valence_residual - bond_order
            assert charge == form.assignment_imbalance(nucleus)
            if charge:
                assert charge == -1
                charged.append(nucleus.identity.symbol)
        element, = charged
        charges[element] += 1
        _assert_valid_replay(form, constitution, order)
    assert charges == indexed_charges
