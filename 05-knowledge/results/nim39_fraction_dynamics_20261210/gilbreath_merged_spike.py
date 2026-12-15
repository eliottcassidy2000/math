"""Check two merged-ancestor first-failure families. Python 3, standard library."""

from itertools import product


def diff(row):
    return [abs(x - y) for x, y in zip(row, row[1:])]


def driver(tape):
    rows = [tape]
    while len(rows[-1]) > 1:
        rows.append(diff(rows[-1]))
    return rows


def backwards(rows, t, x):
    word = []
    while t:
        t -= 1
        a, b = rows[t][x:x + 2]
        assert a != b
        word.append("R" if a < b else "L")
        x += a < b
    return "".join(word), x


def minority(word):
    count = sum(x % 2 for x in word)
    return min(count, len(word) - count)


def switches(word):
    return sum(x % 2 != y % 2 for x, y in zip(word, word[1:]))


def check(Q, family):
    assert Q and not Q & (Q - 1)
    if family == "A":
        n = 8 * Q
        small = (1, 2)
        p, r, x = 4 * Q - 1, 7 * Q - 1, Q + 1
        middle = [1] * Q + [4] * (2 * Q + 1)
        winner = "R" * (2 * Q) + "L" * (2 * Q) + "R" * (4 * Q)
        entering = Q
        lucas = [Q, 2 * Q, 3 * Q]
    else:
        n = 10 * Q
        small = (1, 2, 3, 4, 9, 10)
        p, r, x = 3 * Q - 1, 5 * Q - 1, 5 * Q + 1
        middle = [4] * Q + [1] * (Q + 1)
        winner = "R" * (6 * Q) + "L" * (4 * Q)
        entering = Q - 1
        lucas = [0]

    tape = [1] * (n + 1)
    tape[6 * Q] = 5
    for j in small:
        tape[j * Q] = 2
    rows = driver(tape)
    assert max(w[0] for w in rows[:-1]) == 1 and rows[-1] == [2]
    assert max(i for i in range(n) if min(rows[i])) == r
    assert rows[r] == [1] * x + [3]
    assert max(i for i in range(r) if min(rows[i][x:])) == p
    assert rows[p][x:] == middle
    assert minority(middle) == Q and switches(middle) == 1
    assert diff(middle) == [0] * (Q - 1) + [3] + [0] * (len(middle) - Q - 1)
    assert [j for j, y in enumerate(middle) if y == 4 and not j & ~(r - p)] == lucas
    path, source = backwards(rows, n, 0)
    assert path == winner and source == 6 * Q
    assert path[:n - p].count("R") == x + entering
    pivots = 0
    for j, y in enumerate(middle):
        if y != 4:
            continue
        k = x + j
        top = tape[k:k + p + 1]
        assert top.count(5) == 1 and top.count(1) == p
        assert all(0 in rows[i][k:k + p + 1 - i] for i in range(1, p))
        assert backwards(rows, p, k)[1] == source
        assert [minority(v) for v in (top, middle, rows[r])] == [0, Q, 0]
        assert [switches(v) for v in (top, middle, rows[r])] == [0, 1, 0]
        pivots += 1
    return pivots


def cap_five_runs():
    words = blocks = 0
    for n in range(2, 8):
        for tape in product(range(1, 6), repeat=n):
            words += 1
            rows = driver(tape)
            for r, row in enumerate(rows[1:], 1):
                # Distinct runs within a single strip have disjoint source sets.
                sources = set()
                active = set()
                for j, y in enumerate(row):
                    if y not in (1, 4):
                        sources.clear()
                        active.clear()
                    elif y == 1:
                        sources.update(active)
                        active.clear()
                    else:
                        if not active:
                            blocks += 1
                        _, source = backwards(rows, r, j)
                        assert tape[source] == 5 and source not in sources
                        active.add(source)
    return words, blocks


if __name__ == "__main__":
    print("Q, pivot counts A B")
    for j in range(9):
        Q = 1 << j
        print(Q, check(Q, "A"), check(Q, "B"))
    print("cap five tapes, four-runs", cap_five_runs())
