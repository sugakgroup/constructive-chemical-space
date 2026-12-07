"""Exact counting and optional constrained enumeration for CCS constitutions."""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from heapq import heapify, heappop, heappush
from itertools import islice
from math import comb

from constructive_chemical_space import (
    AllocatedConnection,
    Connection,
    Constitution,
    ElectronAllocation,
    Nucleus,
)

__all__ = [
    "EnumerationLimitExceeded",
    "count_indexed_allocations",
    "count_distinct_allocations",
    "enumerate_allocations",
    "enumerate_lewis_allocations",
    "deduplicate_allocations",
]

_Bounds = tuple[int, int | None]
_Domain = range | tuple[int, ...]
_Edge = tuple[int, int]
_Site = str | Nucleus
_Carrier = tuple[frozenset[Nucleus], frozenset[Connection]]
_MAX_CACHED_AUTOMORPHISMS = 256
_DEFAULT_SHELLS = {"H": 2, "C": 8, "N": 8, "O": 8}
_CORE_ELECTRONS = {"H": 0, "C": 2, "N": 2, "O": 2}


class EnumerationLimitExceeded(RuntimeError):
    """The iterator found an additional eligible result beyond its limit."""

    def __init__(self, limit: int) -> None:
        self.limit = limit
        super().__init__(f"More than {limit} allocations satisfy the enumeration options")


def count_indexed_allocations(constitution: Constitution) -> int:
    """Count all allocations with nuclei temporarily distinguished."""
    nonfree_slots = len(constitution.nuclei) + 2 * len(constitution.connections)
    return comb(constitution.num_electrons + nonfree_slots, nonfree_slots)


def _indexed_edges(constitution: Constitution, nuclei: Sequence[Nucleus]) -> tuple[_Edge, ...]:
    index = {nucleus: i for i, nucleus in enumerate(nuclei)}
    edges = []
    for edge in constitution.connections:
        i, j = index[edge.endpoint1], index[edge.endpoint2]
        edges.append((min(i, j), max(i, j)))
    return tuple(sorted(edges))


def _search(steps: int, assign: Callable[[int], Iterator[None]]) -> Iterator[None]:
    """Visit full assignments, resuming each level's iterator to backtrack."""
    stack = []
    while True:
        if len(stack) == steps:
            yield
        else:
            stack.append(assign(len(stack)))
        while stack:
            try:
                next(stack[-1])
                break
            except StopIteration:
                stack.pop()
        else:
            return


def _colour_ids(keys: Iterable[object]) -> list[int]:
    ids: dict[object, int] = {}
    return [ids.setdefault(key, len(ids)) for key in keys]


def _automorphisms(
    nuclei: Sequence[Nucleus], edges: Sequence[_Edge],
) -> Iterator[tuple[int, ...]]:
    neighbours: list[set[int]] = [set() for _ in nuclei]
    for i, j in edges:
        neighbours[i].add(j)
        neighbours[j].add(i)

    colours = _colour_ids(nucleus.identity for nucleus in nuclei)
    while True:
        refined = _colour_ids(
            (colours[i], tuple(sorted(colours[j] for j in adjacent)))
            for i, adjacent in enumerate(neighbours)
        )
        if refined == colours:
            break
        colours = refined

    colour_classes: dict[int, list[int]] = {}
    for i, colour in enumerate(colours):
        colour_classes.setdefault(colour, []).append(i)
    order = sorted(
        range(len(nuclei)), key=lambda i: (len(colour_classes[colours[i]]), -len(neighbours[i]))
    )
    image = [0] * len(nuclei)
    used = set()

    def assign(depth: int) -> Iterator[None]:
        source = order[depth]
        for target in colour_classes[colours[source]]:
            if target in used:
                continue
            if any(
                (previous in neighbours[source]) != (image[previous] in neighbours[target])
                for previous in order[:depth]
            ):
                continue
            image[source] = target
            used.add(target)
            yield
            used.remove(target)

    for _ in _search(len(nuclei), assign):
        yield tuple(image)


def _slot_permutation(
    image: tuple[int, ...],
    endpoints: Sequence[_Edge],
    endpoint_slot: Mapping[_Edge, int],
) -> tuple[int, ...]:
    # Each oriented pair (i, j) is the allocation at i on {i, j}.
    return (*image, *(endpoint_slot[image[i], image[j]] for i, j in endpoints))


def _slot_cycle_lengths(permutation: Sequence[int]) -> tuple[int, ...]:
    lengths = [1]  # The unassigned-electron slot is always fixed.
    visited = [False] * len(permutation)
    for start in range(len(permutation)):
        if visited[start]:
            continue
        current = start
        length = 0
        while not visited[current]:
            visited[current] = True
            current = permutation[current]
            length += 1
        lengths.append(length)
    return tuple(sorted(lengths))


def _fixed_allocations(num_electrons: int, lengths: tuple[int, ...]) -> int:
    active = [length for length in lengths if length <= num_electrons]
    if all(length == 1 for length in active):
        return comb(num_electrons + len(active) - 1, len(active) - 1)
    # Multiply one geometric series 1/(1-t**length) per labelled cycle.
    ways = [1] + [0] * num_electrons
    for length in active:
        for total in range(length, num_electrons + 1):
            ways[total] += ways[total - length]
    return ways[num_electrons]


def count_distinct_allocations(constitution: Constitution) -> int:
    """Count intrinsic allocations exactly by Burnside's lemma."""
    num_electrons = constitution.num_electrons
    if num_electrons == 0 or not constitution.nuclei:
        return 1
    connected = {
        nucleus
        for edge in constitution.connections
        for nucleus in (edge.endpoint1, edge.endpoint2)
    }
    nuclei = tuple(connected)
    # Isolated nuclei permute independently within each nuclear identity.
    # Sorting their residual counts and taking successive differences gives
    # independent variables of weights 1, ..., their multiplicity.
    isolated = Counter(nucleus.identity for nucleus in constitution.nuclei - connected)
    isolated_weights = tuple(weight for count in isolated.values() for weight in range(1, count + 1))
    edges = _indexed_edges(constitution, nuclei)
    endpoints = (*edges, *((j, i) for i, j in edges))
    endpoint_slot = {pair: slot for slot, pair in enumerate(endpoints, start=len(nuclei))}
    profiles = Counter(
        _slot_cycle_lengths(_slot_permutation(image, endpoints, endpoint_slot))
        for image in _automorphisms(nuclei, edges)
    )
    fixed_sum = sum(
        multiplicity * _fixed_allocations(num_electrons, lengths + isolated_weights)
        for lengths, multiplicity in profiles.items()
    )
    result, remainder = divmod(fixed_sum, sum(profiles.values()))
    if remainder:
        raise ArithmeticError("Burnside sum is not divisible by the automorphism count")
    return result


def _bounds(
    interval: _Bounds | None, ceiling: int, name: str,
) -> tuple[int, int]:
    if interval is None:
        return 0, ceiling
    lower, upper = interval
    if type(lower) is not int or lower < 0:
        raise ValueError(f"{name} lower bound must be a nonnegative integer")
    if upper is not None and (type(upper) is not int or upper < lower):
        raise ValueError(f"{name} upper bound must be None or an integer >= the lower bound")
    return lower, ceiling if upper is None else min(upper, ceiling)


def _integer_values(values: Iterable[int], name: str, minimum: int | None = None) -> tuple[int, ...]:
    unique = set()
    for value in values:
        if type(value) is not int or (minimum is not None and value < minimum):
            raise ValueError(f"{name} expects integer values" if minimum is None else
                             f"{name} expects integer values >= {minimum}")
        unique.add(value)
    return tuple(sorted(unique))


def _site_bounds(
    nuclei: Sequence[Nucleus],
    setting: _Bounds | Mapping[Nucleus, _Bounds] | None,
    ceiling: int,
    name: str,
) -> list[tuple[int, int]]:
    if isinstance(setting, Mapping):
        if set(setting).difference(nuclei):
            raise ValueError(f"{name} refers to a nucleus outside the constitution")
        return [_bounds(setting.get(nucleus), ceiling, name) for nucleus in nuclei]
    bounds = _bounds(setting, ceiling, name)
    return [bounds] * len(nuclei)


def _between(domain: _Domain, lower: int, upper: int) -> Iterable[int]:
    if isinstance(domain, range):
        return range(max(lower, domain.start), min(upper + 1, domain.stop))
    return domain[bisect_left(domain, lower):bisect_right(domain, upper)]


def _form(
    constitution: Constitution,
    nuclei: Sequence[Nucleus],
    residuals: Iterable[int],
    endpoints: Iterable[tuple[int, int, int, int]],
    unassigned: int,
) -> ElectronAllocation:
    assigned = list(residuals)
    allocations = []
    for i, j, ai, aj in endpoints:
        assigned[i] += ai
        assigned[j] += aj
        allocations.append(AllocatedConnection(nuclei[i], nuclei[j], ai, aj))
    return ElectronAllocation(
        constitution.collection, dict(zip(nuclei, assigned)), allocations, unassigned
    )


def _orbit_signature(
    form: ElectronAllocation, carrier: _Carrier,
) -> Callable[[ElectronAllocation], tuple[int, ...]] | None:
    nuclei = tuple(carrier[0])
    edges = _indexed_edges(form.to_constitution(), nuclei)
    endpoints = (*edges, *((j, i) for i, j in edges))
    endpoint_slot = {pair: slot for slot, pair in enumerate(endpoints, start=len(nuclei))}
    images = tuple(islice(_automorphisms(nuclei, edges), _MAX_CACHED_AUTOMORPHISMS + 1))
    if len(images) > _MAX_CACHED_AUTOMORPHISMS:
        return None
    actions = tuple(_slot_permutation(image, endpoints, endpoint_slot) for image in images)

    def signature(allocation: ElectronAllocation) -> tuple[int, ...]:
        by_endpoint = {}
        for edge in allocation.allocated_connections:
            by_endpoint[edge.endpoint1, edge.endpoint2] = edge.allocation1
            by_endpoint[edge.endpoint2, edge.endpoint1] = edge.allocation2
        values = (
            *(allocation.assigned_electrons(nucleus) for nucleus in nuclei),
            *(by_endpoint[nuclei[i], nuclei[j]] for i, j in endpoints),
        )
        return min(tuple(values[index] for index in action) for action in actions)

    return signature


def deduplicate_allocations(allocations: Iterable[ElectronAllocation]) -> Iterator[ElectronAllocation]:
    """Yield first representatives under the core's intrinsic equivalence."""
    representatives: dict[object, list[tuple[ElectronAllocation, _Carrier]]] = {}
    orbits: dict[_Carrier, Callable[[ElectronAllocation], tuple[int, ...]] | None] = {}
    signatures: dict[int, tuple[int, ...]] = {}
    for form in allocations:
        # These invariant histograms only narrow the candidate list.
        nuclei = Counter(
            (nucleus.identity, form.assigned_electrons(nucleus)) for nucleus in form.nuclei
        )
        edges = Counter(
            frozenset(((edge.endpoint1.identity, edge.allocation1),
                       (edge.endpoint2.identity, edge.allocation2)))
            for edge in form.allocated_connections
        )
        key = (form.num_unassigned_electrons, frozenset(nuclei.items()), frozenset(edges.items()))
        carrier = form.nuclei, form.connections
        candidates = representatives.setdefault(key, [])
        signature = None
        for existing, existing_carrier in candidates:
            if existing_carrier == carrier:
                if carrier not in orbits:
                    orbits[carrier] = _orbit_signature(form, carrier)
                orbit = orbits[carrier]
                if orbit is not None:
                    if signature is None:
                        signature = orbit(form)
                    if id(existing) not in signatures:
                        signatures[id(existing)] = orbit(existing)
                    if signature == signatures[id(existing)]:
                        break
                    continue
            if form == existing:
                break
        else:
            candidates.append((form, carrier))
            if signature is not None:
                signatures[id(form)] = signature
            yield form


def _results(
    forms: Iterable[ElectronAllocation], distinct: bool, limit: int | None,
) -> Iterator[ElectronAllocation]:
    if limit is not None and (type(limit) is not int or limit < 0):
        raise ValueError("limit must be a nonnegative integer or None")
    results = deduplicate_allocations(forms) if distinct else forms
    for index, form in enumerate(results):
        if index == limit:
            raise EnumerationLimitExceeded(limit)
        yield form


def _slot_assignments(
    groups: Sequence[Sequence[_Domain]],
    totals: Sequence[tuple[int, int]],
    budget: int,
) -> Iterator[tuple[int, ...]]:
    """Allocate a fixed budget across groups with local subtotal bounds."""
    slots = []
    floor, ceiling = 0, 0
    for domains, (lower, upper) in zip(reversed(groups), reversed(totals)):
        local_min, local_max = 0, 0
        for domain in reversed(domains):
            if not domain:
                return
            slots.append((domain, local_min, local_max, lower, upper, floor, ceiling))
            local_min += domain[0]
            local_max += domain[-1]
        floor += max(lower, local_min)
        ceiling += min(upper, local_max)
        if max(lower, local_min) > min(upper, local_max):
            return

    if not floor <= budget <= ceiling:
        return

    slots.reverse()
    values = [0] * len(slots)
    spent = [0] * (len(slots) + 1)
    subtotals = [0] * (len(slots) + 1)

    def assign(position: int) -> Iterator[None]:
        domain, local_min, local_max, lower, upper, floor, ceiling = slots[position]
        subtotal = subtotals[position]
        remaining = budget - spent[position]
        low = max(lower - subtotal, remaining - ceiling) - local_max
        high = min(upper - subtotal, remaining - floor) - local_min
        for value in _between(domain, low, high):
            values[position] = value
            spent[position + 1] = spent[position] + value
            # A zero-valued slot can remain in the group, so the position
            # of its last slot is tracked separately from local_min/max.
            subtotals[position + 1] = subtotal + value if position not in ends else 0
            yield

    ends = set()
    offset = 0
    for domains in groups:
        offset += len(domains)
        ends.add(offset - 1)
    for _ in _search(len(slots), assign):
        yield tuple(values)


def enumerate_allocations(
    constitution: Constitution,
    *,
    assigned_electrons: _Bounds | Mapping[Nucleus, _Bounds] | None = None,
    endpoint_allocations: Iterable[int] | Mapping[tuple[Nucleus, Nucleus], Iterable[int]] | None = None,
    unassigned_electrons: _Bounds | None = None,
    residual_electrons: _Bounds | Mapping[Nucleus, _Bounds] | None = None,
    distinct: bool = False,
    limit: int | None = None,
) -> Iterator[ElectronAllocation]:
    """Enumerate allocations using inclusive bounds and oriented endpoint domains."""
    nuclei = tuple(constitution.nuclei)
    edges = _indexed_edges(constitution, nuclei)
    budget = constitution.num_electrons
    name = "endpoint_allocations"
    unrestricted = range(budget + 1)
    point_domains: dict[tuple[Nucleus, Nucleus], tuple[int, ...]] = {}
    common_domain: _Domain = unrestricted
    if isinstance(endpoint_allocations, Mapping):
        present = {
            pair for i, j in edges for pair in ((nuclei[i], nuclei[j]), (nuclei[j], nuclei[i]))
        }
        if set(endpoint_allocations) - present:
            raise ValueError(f"{name} refers to an endpoint outside the constitution's connections")
        point_domains = {
            pair: tuple(v for v in _integer_values(values, name, 0) if v <= budget)
            for pair, values in endpoint_allocations.items()
        }
    elif endpoint_allocations is not None:
        common_domain = tuple(v for v in _integer_values(endpoint_allocations, name, 0) if v <= budget)

    residuals = _site_bounds(nuclei, residual_electrons, budget, "residual_electrons")
    totals = _site_bounds(nuclei, assigned_electrons, budget, "assigned_electrons")
    neighbours: list[list[int]] = [[] for _ in nuclei]
    for i, j in edges:
        neighbours[i].append(j)
        neighbours[j].append(i)

    groups: list[list[_Domain]] = []
    residual_slots = []
    endpoint_slots = {}
    slot = 0
    for i, adjacent in enumerate(neighbours):
        lower, upper = residuals[i]
        domains: list[_Domain] = [range(lower, upper + 1)]
        residual_slots.append(slot)
        slot += 1
        for j in adjacent:
            domains.append(point_domains.get((nuclei[i], nuclei[j]), common_domain))
            endpoint_slots[i, j] = slot
            slot += 1
        groups.append(domains)
    lower, upper = _bounds(unassigned_electrons, budget, "unassigned_electrons")
    groups.append([range(lower, upper + 1)])
    totals.append((lower, upper))

    forms = (
        _form(
            constitution, nuclei, (values[k] for k in residual_slots),
            ((i, j, values[endpoint_slots[i, j]], values[endpoint_slots[j, i]]) for i, j in edges),
            values[-1],
        )
        for values in _slot_assignments(groups, totals, budget)
    )
    yield from _results(forms, distinct, limit)


def _site_settings(nuclei: Sequence[Nucleus], setting: Mapping[_Site, object], name: str) -> None:
    allowed = set(nuclei) | _DEFAULT_SHELLS.keys()
    if set(setting) - allowed:
        raise ValueError(f"{name} keys must be supported element symbols or nuclei in the constitution")


def _has_sum(options: Sequence[int], lower: int, upper: int) -> bool:
    index = bisect_left(options, lower)
    return index < len(options) and options[index] <= upper


def _ordered_bond_domains(
    domains: Sequence[tuple[_Edge, tuple[int, ...]]], n: int,
) -> list[tuple[_Edge, tuple[int, ...]]]:
    """Place narrow domains first and break ties by finishing local constraints."""
    incident: list[set[int]] = [set() for _ in range(n)]
    for index, ((i, j), _) in enumerate(domains):
        incident[i].add(index)
        incident[j].add(index)

    def priority(index: int) -> tuple[int, int, int, int]:
        (i, j), domain = domains[index]
        low, high = sorted((len(incident[i]), len(incident[j])))
        return len(domain), low, high, index

    pending = [priority(index) for index in range(len(domains))]
    heapify(pending)
    ordered = []
    while pending:
        entry = heappop(pending)
        index = entry[-1]
        (i, j), _ = domains[index]
        if index not in incident[i] or entry != priority(index):
            continue
        ordered.append(domains[index])
        incident[i].remove(index)
        incident[j].remove(index)
        for neighbour in incident[i] | incident[j]:
            heappush(pending, priority(neighbour))
    return ordered


def _bond_assignments(
    edges: Sequence[_Edge],
    orders: tuple[int, ...],
    bond_sums: Sequence[tuple[int, ...]],
) -> Iterator[tuple[Sequence[_Edge], tuple[int, ...], tuple[int, ...]]]:
    degrees = [0] * len(bond_sums)
    for i, j in edges:
        degrees[i] += 1
        degrees[j] += 1
    domains = []
    for i, j in edges:
        domain = tuple(
            order for order in orders if all(
                _has_sum(bond_sums[k], order + (degrees[k] - 1) * orders[0],
                         order + (degrees[k] - 1) * orders[-1])
                for k in (i, j)
            )
        )
        if not domain:
            return
        domains.append(((i, j), domain))
    domains = _ordered_bond_domains(domains, len(bond_sums))
    sorted_edges = tuple(edge for edge, _ in domains)
    remaining_min = [0] * len(bond_sums)
    remaining_max = [0] * len(bond_sums)
    for (i, j), domain in domains:
        for k in (i, j):
            remaining_min[k] += domain[0]
            remaining_max[k] += domain[-1]

    sums = [0] * len(bond_sums)
    values = [0] * len(edges)

    def assign(position: int) -> Iterator[None]:
        (i, j), domain = domains[position]
        for k in (i, j):
            remaining_min[k] -= domain[0]
            remaining_max[k] -= domain[-1]
        for value in domain:
            if not all(
                _has_sum(bond_sums[k], sums[k] + value + remaining_min[k],
                         sums[k] + value + remaining_max[k])
                for k in (i, j)
            ):
                continue
            values[position] = value
            sums[i] += value
            sums[j] += value
            yield
            sums[i] -= value
            sums[j] -= value
        for k in (i, j):
            remaining_min[k] += domain[0]
            remaining_max[k] += domain[-1]

    for _ in _search(len(edges), assign):
        yield sorted_edges, tuple(values), tuple(sums)


def _lewis_assignments(
    domains: Sequence[tuple[int, ...]],
    atomic_numbers: Sequence[int],
    assigned_range: tuple[int, int],
    charged_range: tuple[int, int],
) -> Iterator[tuple[int, ...]]:
    n = len(domains)
    minimum = [0] * (n + 1)
    maximum = [0] * (n + 1)
    min_charged = [0] * (n + 1)
    max_charged = [0] * (n + 1)
    for i in reversed(range(n)):
        domain = domains[i]
        minimum[i] = minimum[i + 1] + domain[0]
        maximum[i] = maximum[i + 1] + domain[-1]
        min_charged[i] = min_charged[i + 1] + (atomic_numbers[i] not in domain)
        max_charged[i] = max_charged[i + 1] + (domain != (atomic_numbers[i],))

    lo, hi = assigned_range
    c_lo, c_hi = charged_range
    if minimum[0] > hi or maximum[0] < lo or min_charged[0] > c_hi or max_charged[0] < c_lo:
        return
    used_electrons = [0] * (n + 1)
    charged_atoms = [0] * (n + 1)
    values = [0] * n

    def assign(i: int) -> Iterator[None]:
        for value in domains[i]:
            total = used_electrons[i] + value
            charged = charged_atoms[i] + (atomic_numbers[i] != value)
            if (
                total + minimum[i + 1] <= hi and total + maximum[i + 1] >= lo
                and charged + min_charged[i + 1] <= c_hi and charged + max_charged[i + 1] >= c_lo
            ):
                values[i] = value
                used_electrons[i + 1] = total
                charged_atoms[i + 1] = charged
                yield

    for _ in _search(n, assign):
        yield tuple(values)


def enumerate_lewis_allocations(
    constitution: Constitution,
    *,
    preserve_core: bool = True,
    shell_electrons: Mapping[_Site, int | None] | None = None,
    bond_orders: Iterable[int] = (1, 2, 3),
    formal_charges: Mapping[_Site, Iterable[int]] | None = None,
    charged_atoms: _Bounds | None = None,
    unassigned_electrons: _Bounds | None = (0, 0),
    distinct: bool = False,
    limit: int | None = None,
) -> Iterator[ElectronAllocation]:
    """Enumerate closed-shell H/C/N/O forms by pruning allowed local bond-order sums."""
    nuclei = tuple(constitution.nuclei)
    edges = _indexed_edges(constitution, nuclei)
    shells = {} if shell_electrons is None else shell_electrons
    charges = {} if formal_charges is None else formal_charges
    _site_settings(nuclei, shells, "shell_electrons")
    _site_settings(nuclei, charges, "formal_charges")
    if any(
        target is not None and (type(target) is not int or target < 0)
        for target in shells.values()
    ):
        raise ValueError("shell_electrons expects nonnegative integers or None")
    charge_domains = {
        site: _integer_values(values, "formal_charges") for site, values in charges.items()
    }
    if any(nucleus.identity.symbol not in _DEFAULT_SHELLS for nucleus in nuclei):
        raise ValueError("Lewis enumeration supports only H, C, N, and O")
    orders = _integer_values(bond_orders, "bond_orders", 1)
    budget = constitution.num_electrons
    free_min, free_max = _bounds(unassigned_electrons, budget, "unassigned_electrons")
    charged_range = _bounds(charged_atoms, len(nuclei), "charged_atoms")
    if (edges and not orders) or free_min > free_max or charged_range[0] > charged_range[1]:
        yield from _results((), distinct, limit)
        return

    degrees = [0] * len(nuclei)
    for i, j in edges:
        degrees[i] += 1
        degrees[j] += 1
    numbers = tuple(nucleus.identity.atomic_number for nucleus in nuclei)
    site_options: list[dict[int, tuple[int, ...]]] = []
    for nucleus, number, degree in zip(nuclei, numbers, degrees):
        element = nucleus.identity.symbol
        core = _CORE_ELECTRONS[element] if preserve_core else 0
        shell = shells.get(nucleus, shells.get(element, _DEFAULT_SHELLS[element]))
        charges_here = charge_domains.get(nucleus, charge_domains.get(element, (0,)))
        lower = degree * orders[0] if degree else 0
        upper = degree * orders[-1] if degree else 0
        sums: dict[int, list[int]] = {}
        for charge in charges_here:
            # Equal endpoint sharing leaves one electron per unit bond order
            # with each atom, so the Lewis charge equals Z - assigned here.
            assigned = number - charge
            if not core <= assigned <= budget - free_min:
                continue
            # Nonbonding valence = assigned - core - s; shell occupancy
            # adds both ends of every bond and equals assigned - core + s.
            valence = assigned - core
            possible = (shell - valence,) if shell is not None else range(lower, min(upper, valence) + 1)
            for s in possible:
                if lower <= s <= min(upper, valence) and (valence - s) % 2 == 0:
                    sums.setdefault(s, []).append(assigned)
        site_options.append({s: tuple(sorted(assigned)) for s, assigned in sums.items()})

    def forms() -> Iterator[ElectronAllocation]:
        if any(not options for options in site_options):
            return
        bond_sums = [tuple(sorted(options)) for options in site_options]
        assigned_range = (budget - free_max, budget - free_min)
        for sorted_edges, values, sums in _bond_assignments(edges, orders, bond_sums):
            domains = [options[s] for options, s in zip(site_options, sums)]
            for assigned in _lewis_assignments(domains, numbers, assigned_range, charged_range):
                yield _form(
                    constitution, nuclei, (a - s for a, s in zip(assigned, sums)),
                    ((i, j, value, value) for (i, j), value in zip(sorted_edges, values)),
                    budget - sum(assigned),
                )

    yield from _results(forms(), distinct, limit)
