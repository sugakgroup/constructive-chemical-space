"""Extended replay (SI S2.6) and its agreement with core replay (S13)."""

import warnings

import pytest

from constructive_chemical_space import (
    Adj, Con, Del, Ele, ElectronAllocation, End, ExtendedWord,
    InapplicableOperationError, InapplicableOperationWarning, Macro,
    Nuc, PracticalWord, Rem, Sub, Trf, Word,
)


def test_removal_preserves_issued_addresses_and_reservations():
    word = ExtendedWord([Nuc("C", u=3), Nuc("O", u=2), Ele(), Rem(-1)])
    state = word.replay_state(on_inapplicable="error")
    assert state.m == 2 and state.num_nuclei == 1
    assert state.resolve_address(-2) is state.resolve_address(0)
    assert state.reservation_at(-2) == 3
    assert state.resolve_address(-1) is state.resolve_address(1) is None
    with pytest.raises(KeyError):
        state.reservation_at(1)
    assert state.form.num_unassigned_electrons == 1
    assert state.form.num_electrons == 7

    grown = word.append(Nuc("N", u=1)).append(Con(-3, -1, 1, 2))
    state = grown.replay_state(on_inapplicable="error")
    assert state.m == 3 and state.num_nuclei == 2
    assert state.resolve_address(-2) is state.resolve_address(1) is None
    assert state.resolve_address(-1) is state.resolve_address(2)
    assert state.resolve_address(2).identity.symbol == "N"
    assert state.reservation_at(-1) == 1
    assert state.form == ElectronAllocation.from_indexed(
        ["C", "N"], [6, 7], [(0, 1, 1, 2)], num_unassigned_electrons=1,
    )
    assert word.replay_state().m == 2


def test_removing_every_nucleus_does_not_reset_the_next_address():
    empty = ExtendedWord([Nuc("H"), Nuc("H"), Rem(0), Rem(1)])
    state = empty.replay_state(on_inapplicable="error")
    assert state.m == 2 and state.num_nuclei == 0
    assert state.form == Word().replay()
    assert all(state.resolve_address(i) is None for i in (-2, -1, 0, 1))
    state = empty.append(Nuc("B")).replay_state(on_inapplicable="error")
    assert state.resolve_address(2) is state.resolve_address(-1)
    assert state.resolve_address(2).identity.symbol == "B"
    assert state.resolve_address(0) is None


def test_adj_reclaims_old_budget_and_del_releases_both_endpoints():
    word = ExtendedWord([Nuc("C", 1), Nuc("O", 2), Con(0, 1, 1, 2)])
    adjusted = word.append(Adj(1, 0, 2, 0))
    assert adjusted.replay(on_inapplicable="error") == ElectronAllocation.from_indexed(
        ["C", "O"], [1, 2], [(0, 1, 0, 2)]
    )
    zeros = adjusted.append(Adj(0, 1, 0, 0))
    assert zeros.to_constitution(on_inapplicable="error") == word.to_constitution()
    with pytest.raises(InapplicableOperationError):
        zeros.append(Rem(0)).replay(on_inapplicable="error")
    for connected in (adjusted, zeros):
        deleted = connected.append(Del(-1, -2))
        assert deleted.replay(on_inapplicable="error") == ElectronAllocation.from_indexed(
            ["C", "O"], [1, 2], []
        )


def test_transfers_between_disconnected_nuclei_and_pool_then_subtract():
    tokens = [
        Nuc("H", 2), Nuc("O", 0), Trf(0, 1, 2), Trf(1, None, 2),
        Trf(None, 0, 1), Trf(0, 1, 0),
    ]
    target = ElectronAllocation.from_indexed(["H", "O"], [1, 0], [], 1)
    assert ExtendedWord(tokens).replay(on_inapplicable="error") == target
    assert ExtendedWord([*tokens, Sub()]).replay(on_inapplicable="error") == (
        ElectronAllocation.from_indexed(["H", "O"], [1, 0], [])
    )


@pytest.mark.parametrize("bad", [
    Rem(0),                       # has a connection
    Rem(-1),                      # removed address
    Sub(),                        # empty pool
    Del(0, -3),                   # both refer to address 0
    Del(0, -1),                   # removed endpoint
    Trf(0, None, 1),              # the only assigned electron is allocated
    Trf(None, 0, 1),              # empty pool
    Trf(None, None, 0),           # aliased pool
    Trf(0, -3, 0),                # aliased nucleus
    Trf(None, -1, 0),             # missing destination even for zero transfer
    Adj(0, 1, 0, 2),              # only the first requested endpoint fits
    Adj(0, -3, 0, 0),             # both refer to address 0
    Adj(0, -1, 0, 0),             # removed endpoint
    Con(0, -1, 0, 0),             # core token addressing a hole
])
def test_inapplicable_edit_keeps_every_field_and_reports_its_position(bad):
    prefix = [Nuc("H", u=1), Nuc("O", 1), Nuc("He"), Rem(-1), Con(0, 1, 1, 1)]
    word = ExtendedWord([*prefix, bad, Ele()])
    expected = ExtendedWord([*prefix, Ele()]).replay()
    with pytest.warns(InapplicableOperationWarning, match="extended token 6") as caught:
        state = word.replay_state()
    assert len(caught) == 1
    assert state.form == expected
    assert state.m == 3 and state.num_nuclei == 2
    assert state.reservation_at(0) == 1 and state.resolve_address(2) is None
    with pytest.raises(InapplicableOperationError, match="extended token 6"):
        word.replay(on_inapplicable="error")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert word.replay(on_inapplicable="silent") == expected


def test_delete_and_adjust_require_an_existing_connection():
    word = ExtendedWord([Nuc("H"), Nuc("H")])
    for edit in (Del(0, 1), Adj(0, 1, 0, 0)):
        with pytest.raises(InapplicableOperationError):
            word.append(edit).replay(on_inapplicable="error")
        assert word.append(edit).replay(on_inapplicable="silent") == word.replay()


def test_allocation_edits_reach_another_form_of_the_same_constitution():
    prefix = [Nuc("H"), Nuc("He"), Rem(1), Nuc("O", 2), Con(0, 2, 1, 1)]
    clear = [Adj(0, 2, 0, 0), Trf(0, None, 1), Trf(2, None, 2)]
    rebuild = [Trf(None, 0, 2), Trf(None, 2, 1), Adj(2, 0, 0, 2)]
    constitution = ExtendedWord(prefix).to_constitution(on_inapplicable="error")
    assert ExtendedWord([*prefix, *clear]).replay(on_inapplicable="error") == (
        constitution.all_unassigned_form()
    )
    result = ExtendedWord([*prefix, *clear, *rebuild]).replay(on_inapplicable="error")
    assert result == ElectronAllocation.from_indexed(["H", "O"], [2, 1], [(0, 1, 2, 0)])
    assert result.to_constitution() == constitution


@pytest.mark.parametrize("tokens", [
    [], [Ele()], [Nuc("O", u=2), Nuc("H"), Con(0, -1, 1, 1)],
    [Con(0, 1, 0, 0), Nuc("C"), Ele()],
])
def test_extended_replay_agrees_with_core_on_core_words(tokens):
    core = Word(tokens)
    extended = ExtendedWord(core)
    assert extended.replay(on_inapplicable="silent") == core.replay(on_inapplicable="silent")
    assert extended.to_constitution(on_inapplicable="silent") == (
        core.to_constitution(on_inapplicable="silent")
    )


@pytest.mark.parametrize("edit", [Rem(0), Sub(), Del(0, 1), Trf(None, 0, 1), Adj(0, 1, 0, 0)])
def test_existing_core_and_practical_alphabets_stay_restricted(edit):
    with pytest.raises(TypeError):
        Word([edit])
    with pytest.raises(TypeError):
        Word().append(edit)
    with pytest.raises(TypeError):
        PracticalWord([edit])
    with pytest.raises(TypeError):
        Macro("test", [edit])


@pytest.mark.parametrize(("factory", "args"), [
    (Rem, (True,)), (Rem, (None,)), (Del, (0, 1.5)),
    (Trf, (False, None, 1)), (Trf, (0, "pool", 1)),
    (Trf, (0, None, -1)), (Trf, (None, 1, False)),
    (Adj, (None, 1, 0, 0)), (Adj, (0, 1, -1, 0)), (Adj, (0, 1, 0, True)),
])
def test_malformed_edits_are_rejected_at_construction(factory, args):
    with pytest.raises((TypeError, ValueError)):
        factory(*args)


def test_extended_word_rejects_practical_tokens():
    with pytest.raises(TypeError):
        ExtendedWord([End()])
    with pytest.raises(TypeError):
        ExtendedWord().append(Macro("empty", [])())


def test_word_visualization_uses_only_surviving_nuclei_in_issued_order():
    from constructive_chemical_space.ccs import _visual_source

    word = ExtendedWord([Nuc("O"), Nuc("H"), Nuc("B"), Rem(1), Nuc("C")])
    form, order, kind = _visual_source(word)
    assert kind == "allocation" and set(order) == form.nuclei
    assert tuple(v.identity.symbol for v in order) == ("O", "B", "C")
