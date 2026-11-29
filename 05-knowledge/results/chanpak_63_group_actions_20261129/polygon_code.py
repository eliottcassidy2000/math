"""Check the Moore code construction on the Petersen and Hoffman–Singleton graphs."""
from collections import Counter
from itertools import combinations


def petersen():
    labels = list(combinations(range(5), 2))
    return [{j for j, b in enumerate(labels) if set(a).isdisjoint(b)} for a in labels]


def hoffman_singleton():
    rows = [set() for _ in range(50)]

    def edge(x, y):
        rows[x].add(y)
        rows[y].add(x)

    for a in range(5):
        for i in range(5):
            edge(5 * a + i, 5 * a + (i + 1) % 5)
            edge(25 + 5 * a + i, 25 + 5 * a + (i + 2) % 5)
            for b in range(5):
                edge(5 * a + i, 25 + 5 * b + (i + a * b) % 5)
    return rows


def recover(words):
    """Read rows/columns in independent orders and arbitrary coordinate alphabets."""
    n = len(words)
    d = int((n - 1) ** 0.5)
    assert n == 1 + d * d
    normalized = [[] for _ in words]
    for column in zip(*words):
        counts = Counter(column)
        assert sorted(counts.values()) == [1, d, d * d - d]
        for row, symbol in enumerate(column):
            normalized[row].append(counts[symbol])
    assert all(sum(x != y for x, y in zip(a, b)) == 2 * d
               for a, b in combinations(normalized, 2))
    assert all(row.count(1) == 1 and row.count(d) == d for row in normalized)
    centers = [row.index(1) for row in normalized]
    rows = [set() for _ in words]
    for center, row in zip(centers, normalized):
        rows[center] = {j for j, count in enumerate(row) if count == d}
    for i, j in combinations(range(n), 2):
        assert (i in rows[j]) == (j in rows[i])
        assert len(rows[i] & rows[j]) == int(j not in rows[i])
    return rows


def check(graph, p):
    n, d = len(graph), len(graph[0])
    t = pow(2, -1, p)
    words = [[t if i == j else int(j in graph[i]) for j in range(n)] for i in range(n)]
    differences = [[(a - b) % p for a, b in zip(row, words[0])] for row in words]
    assert all(sum(x * y for x, y in zip(a, b)) % p == 0
               for a in differences for b in differences)
    assert all(sum(x * words[i][j] for i, x in enumerate(delta)) % p == 0
               for j in range(n) for delta in differences)
    # Reread after a field translation independently in each column and a row reversal.
    assert recover([[(x + j) % p for j, x in enumerate(row)] for row in words[::-1]]) == graph
    print(f"d={d}: {n} words, distance {2*d}, self-orthogonal differences mod {p}")


if __name__ == "__main__":
    check(petersen(), 3)
    check(hoffman_singleton(), 5)
    d = 57
    # Squared version of 2d+1 <= (3/2)m + sqrt(m-1).
    first = next(m for m in range(1, 115)
                 if (2 * (2*d + 1) - 3*m <= 0 or (2 * (2*d + 1) - 3*m)**2 <= 4*(m-1)))
    assert first == 72 and 57**2 + 1 - 58 == 3192
    print("degree 57: any relation requires at least", first, "rows; pair differences use", 114)
