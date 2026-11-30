"""Compare the schedule predicate with exchange-word ideals through four workers.

Relabel positions so the first matching is the identity. Compress each maximal
run of identical matchings to one slot. Stretching the runs preserves activity
order, the schedule predicate, and the word. A schedule with k runs therefore
represents binomial(n*n, k) schedules of positive length at most n*n.
"""

from itertools import permutations
from math import comb


def schedules(n, matchings):
    """Generate every compressed schedule in which each pair occupies one interval."""
    workers = range(n)
    initial = tuple(workers)
    starts = [[0 if m == w else None for w in workers] for m in workers]

    def extend(slots, starts):
        yield slots, starts
        for following in matchings:
            changed = [m for m in workers if following[m] != slots[-1][m]]
            if not changed or any(starts[m][following[m]] is not None for m in changed):
                continue
            new_starts = [row.copy() for row in starts]
            for m in changed:
                new_starts[m][following[m]] = len(slots)
            yield from extend(slots + [following], new_starts)

    yield from extend([initial], starts)


def exchange_word(slots):
    """Decompose each change into disjoint cycles and compute predecessor closures."""
    workers = range(len(slots[0]))
    last_closure = [0 for _ in workers]
    word = []
    for time, (before, after) in enumerate(zip(slots, slots[1:])):
        visited = set()
        for first in workers:
            if first in visited or before[first] == after[first]:
                continue
            cycle = []
            m = first
            while m not in visited:
                visited.add(m)
                cycle.append(m)
                m = before.index(after[m])
            assert m == first and len(cycle) >= 2
            predecessors = 0
            for m in cycle:
                predecessors |= last_closure[m]
            for m in cycle:
                last_closure[m] = predecessors | (1 << len(word))
            word.append((time, cycle, predecessors))
    return word


def ideal_outputs(initial, word):
    outputs = {}
    for mask in range(1 << len(word)):
        assignment = list(initial)
        for i, (_, cycle, predecessors) in enumerate(word):
            if not mask & (1 << i):
                continue
            if mask & predecessors != predecessors:
                break
            positions = [assignment[m] for m in cycle]
            for j, m in enumerate(cycle):
                assignment[m] = positions[(j + 1) % len(cycle)]
        else:
            assignment = tuple(assignment)
            assert assignment not in outputs
            outputs[assignment] = mask
    return outputs


def admitted_assignments(starts, matchings):
    """Evaluate the two conjuncts in H1. None denotes a zero-duration pair."""
    for assignment in matchings:
        chosen = [starts[m][w] for m, w in enumerate(assignment)]
        if any(t is None for t in chosen):
            continue
        if all(
            t is None or t >= chosen[m] or t <= chosen[assignment.index(w)]
            for m, row in enumerate(starts)
            for w, t in enumerate(row)
        ):
            yield assignment


def audit(n):
    matchings = list(permutations(range(n)))
    # At T = 0 all durations are zero, so no bijection satisfies positivity.
    assert not list(admitted_assignments([[None] * n for _ in range(n)], matchings))
    reduced = timed = simultaneous = admitted = 0
    for slots, starts in schedules(n, matchings):
        reduced += 1
        timed += comb(n * n, len(slots))
        word = exchange_word(slots)
        if len(word) > len({time for time, _, _ in word}):
            simultaneous += 1
        outputs = ideal_outputs(slots[0], word)
        selected = {}
        for assignment in admitted_assignments(starts, matchings):
            mask = 0
            for i, (time, cycle, _) in enumerate(word):
                future = [starts[m][assignment[m]] > time for m in cycle]
                assert all(future) == any(future)
                if all(future):
                    mask |= 1 << i
            selected[assignment] = mask
        assert selected == outputs
        admitted += len(selected)
    return reduced, timed, simultaneous, admitted


if __name__ == "__main__":
    expected = [
        (1, 1, 0, 1),
        (2, 10, 0, 3),
        (14, 861, 0, 35),
        (2366, 8778968, 507, 13253),
    ]
    print("workers  reduced_schedules  timed_schedules  simultaneous_schedules  admissible_pairs")
    for n, counts in enumerate(expected, 1):
        actual = audit(n)
        assert actual == counts, (n, actual)
        print(n, *actual)
