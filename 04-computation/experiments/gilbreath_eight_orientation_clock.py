"""Integer-word checks for the spacing of relaxed Gilbreath candidates."""
from itertools import combinations, product


def check(ok):
    if not ok:
        raise ArithmeticError("failed spacing check")


def candidates(word):
    rows = [word]
    while len(rows[-1]) > 1:
        x = rows[-1]
        rows.append(tuple(abs(b-a) for a, b in zip(x, x[1:])))
    s = 0
    for n, row in enumerate(rows):
        check(row[0] % 2 == sum(word[i] for i in range(n+1) if i & n == i) % 2)
        if row[0] % 2:
            s = n
            continue
        a = n-s
        if s < 2 or rows[s][a] % 3 or any(x % 3 == 0 for x in rows[s][:a]):
            continue
        for u in range(2, s+1):
            if all(x % 3 == 1 for x in rows[u-1][a:n-u+2]):
                yield n, s, a, u


def main():
    total = hits = same = changes = 0
    witnesses = {}
    for tail in product((1, 2, 5, 6), repeat=9):
        word = (1,)+tail
        events = list(candidates(word))
        total += 1
        hits += len(events)
        for (n, s, a, u), (m, t, b, v) in combinations(events, 2):
            check(t > n)
            d = max(u, v)
            if (a, u) == (b, v):
                same += 1
                witnesses.setdefault('same', (word, events))
            else:
                changes += 1
                check(n+1-max(a, b) < d)
                if s+1 >= d:
                    check(b >= n+2-d and m >= 2*n+3-d)
                    witnesses.setdefault('switch', (word, events))
        for i, (n, s, a, u) in enumerate(events[:-1]):
            if events[i+1][2:] != (a, u):
                for j in range(i+1, len(events)):
                    d = max(event[3] for event in events[i:j+1])
                    if d <= s+1:
                        check(events[j][2] >= n+2-d)
    print(total, hits, same, changes, witnesses)
    check((total, hits, same, changes) == (262144, 80976, 4496, 4512))


if __name__ == "__main__":
    main()
