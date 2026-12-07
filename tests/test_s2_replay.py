import warnings

import pytest

from constructive_chemical_space import (
    Con, Ele, InapplicableOperationError, InapplicableOperationWarning, Nuc, Word,
)


def test_nuc_default_assigns_atomic_number():
    state = Word([Nuc("O")]).replay_state()
    o = state.address_table[0]
    assert state.form.assigned_electrons(o) == 8


def test_explicit_zero_assignment_is_not_neutral_shorthand():
    state = Word([Nuc("H", 0)]).replay_state()
    h = state.address_table[0]
    assert state.form.assigned_electrons(h) == 0


def test_reservation_u_does_not_change_core_replay():
    assert Word([Nuc("C", 6, 0)]).replay() == Word([Nuc("C", 6, 4)]).replay()


def test_unassigned_electron_installation():
    d = Word([Ele()]).replay()
    assert len(d.nuclei) == 0
    assert d.num_unassigned_electrons == 1
    assert d.num_electrons == 1


def test_interleaved_water_construction():
    w = Word([
        Nuc("O"),
        Nuc("H"),
        Con(0, 1, 1, 1),
        Nuc("H"),
        Con(0, 2, 1, 1),
    ])
    state = w.replay_state()
    o, h1, h2 = state.address_table
    assert state.form.residual_electrons(o) == 6
    assert state.form.residual_electrons(h1) == 0
    assert state.form.residual_electrons(h2) == 0


def test_noop_and_relative_address_behavior():
    tested = Word([
        Con(0, 1, 1, 1),
        Nuc("H"),
        Nuc("H"),
        Con(-2, -1, 1, 1),
        Con(0, 1, 0, 0),
    ]).replay(on_inapplicable="silent")
    reference = Word([Nuc("H"), Nuc("H"), Con(0, 1, 1, 1)]).replay()
    assert tested == reference


def test_two_addresses_resolving_to_same_nucleus_make_con_noop():
    tested = Word([
        Nuc("H"),
        Nuc("H"),
        Con(1, -1, 0, 0),
    ]).replay(on_inapplicable="silent")
    assert len(tested.connections) == 0


def test_insufficient_residual_budget_makes_con_noop():
    tested = Word([
        Nuc("H"),
        Nuc("H"),
        Con(0, 1, 2, 0),
    ]).replay(on_inapplicable="silent")
    assert len(tested.connections) == 0

def test_con_noop_returns_entire_original_execution_state():
    base = Word([Nuc("H"), Nuc("H")]).replay_state()
    assert base.apply(Con(0, 1, 2, 0), on_inapplicable="silent") is base
    assert base.apply(Con(1, -1, 0, 0), on_inapplicable="silent") is base
    assert base.apply(Con(0, 9, 0, 0), on_inapplicable="silent") is base
    with_edge = base.apply(Con(0, 1, 0, 0))
    assert with_edge is not base
    assert with_edge.apply(Con(0, 1, 1, 1), on_inapplicable="silent") is with_edge


def test_nuc_and_ele_remain_executable_after_inapplicable_connection():
    d = Word([Con(0, 1, 1, 1), Nuc("H"), Ele(), Nuc("H")]).replay(on_inapplicable="silent")
    assert len(d.nuclei) == 2
    assert d.num_unassigned_electrons == 1
    assert len(d.connections) == 0


@pytest.mark.parametrize(("bad", "reason"), [
    (Con(2, 8, 0, 0), "address 8 out of range"),
    (Con(-1, 2, 0, 0), "same nucleus"),
    (Con(1, 0, 0, 0), "already exists"),
    (Con(0, 2, 1, 0), "address 0 (requested 1, available 0)"),
    (Con(0, 2, 0, 2), "address 2 (requested 2, available 1)"),
])
def test_replay_diagnostics_identify_the_step_and_preserve_noop(bad, reason):
    prefix = [Nuc("H"), Nuc("H"), Nuc("H"), Con(0, 1, 1, 1)]
    word = Word([*prefix, bad, Ele()])
    reference = Word([*prefix, Ele()]).replay()
    expected = f"core token 5: {bad!r}: "
    with pytest.warns(InapplicableOperationWarning) as caught:
        assert word.replay() == reference
    assert len(caught) == 1
    message = str(caught[0].message)
    assert message.startswith(expected) and reason in message
    with pytest.raises(InapplicableOperationError) as exc:
        word.replay(on_inapplicable="error")
    assert str(exc.value) == message
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert word.replay(on_inapplicable="silent") == reference


def test_invalid_mode_is_rejected_even_for_an_empty_word():
    with pytest.raises(ValueError):
        Word().replay(on_inapplicable="typo")
