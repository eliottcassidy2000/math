"""Integer-word checks for the spacing of relaxed Gilbreath candidates."""
from itertools import combinations, product


def check(ok):
    if not ok:
        raise ArithmeticError("failed spacing check")


def candidates(word, totals):
    rows = [word]
    while len(rows[-1]) > 1:
        x = rows[-1]
        rows.append(tuple(abs(b-a) for a, b in zip(x, x[1:])))
    s = 0
    bits = [row[0] % 2 for row in rows]
    first = {}
    for n, row in enumerate(rows):
        check(row[0] % 2 == sum(word[i] for i in range(n+1) if i & n == i) % 2)
        if row[0] % 2:
            s = n
            continue
        a = n-s
        # A single common observation row, with a changing schedule.
        r = 2 if n < 7 else 3
        selected = False
        if r <= s:
            j = max((i for i, value in enumerate(rows[r][:n-r+1])
                     if value % 3), default=-1)
            if j == a-1 and all(any(bits[h:h+a]) for h in range(r, s+1)) and s not in first:
                for old_s, (k, old_r) in first.items():
                    totals[1] += 1
                    check(s > k)
                    if r <= old_s:
                        totals[2] += 1
                        check(n >= 2*k+3-r and a >= k+2-r)
                totals[0] += 1
                selected = True
                first[s] = (n, r)
        if s < 2 or rows[s][a] % 3 or any(x % 3 == 0 for x in rows[s][:a]):
            continue
        for u in range(2, s+1):
            if all(x % 3 == 0 for x in rows[u][a:n-u+1]):
                strong = all(x % 3 == 1 for x in rows[u-1][a:n-u+2])
                # q_h cannot be a multiple of 3, by the strip and its left edge.
                check(all(rows[h][a-1] % 3 for h in range(u, s+1)))
                passes = all(any(bits[h:h+a]) for h in range(u, s+1))
                if all(rows[h][0] <= 1 for h in range(n)):
                    check(passes)
                    if u <= r <= s:
                        check(selected)
                        totals[3] += 1
                yield (n, s, a, u), passes, strong


def main():
    total = hits = same = changes = 0
    witnesses = {}
    kept = kept_pairs = weak = weak_pairs = early = 0
    totals = [0]*4
    for tail in product((1, 2, 5, 6), repeat=9):
        word = (1,)+tail
        records = list(candidates(word, totals))
        # The least witness suffices for the weakest test. All larger
        # depths have a weaker spacing bound and a stricter size premise.
        broad = {}
        for event, ok, strong in records:
            if ok:
                broad.setdefault(event[0], event)
        weak += len(broad)
        for (n, s, a, u), (m, t, b, v) in combinations(broad.values(), 2):
            weak_pairs += 1
            d = max(u, v)
            check(t > n)
            if d <= s:
                early += 1
                witnesses.setdefault("common depth pair", (word, list(broad.values())))
                check(b >= n+2-d and m >= 2*n+3-d)
        records = [(event, ok) for event, ok, strong in records if strong]
        events = [event for event, _ in records]
        filtered = [event for event, ok in records if ok]
        kept += len(filtered)
        for (n, s, a, u), (m, t, b, v) in combinations(filtered, 2):
            kept_pairs += 1
            witnesses.setdefault('filtered pair', (word, filtered))
            check((a, u) != (b, v))
            check(b >= n+2-max(u, v) or s+1 < max(u, v))
            check(m >= 2*n+3-max(u, v) or s+1 < max(u, v))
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
    print("single row", totals)
    check(totals == [45450, 353, 26, 15393])
    print(weak, weak_pairs, early, kept, kept_pairs)
    print(total, hits, same, changes, witnesses)
    check((weak, weak_pairs, early, kept, kept_pairs) == (101851, 12709, 162, 66523, 3853))
    check((total, hits, same, changes) == (262144, 80976, 4496, 4512))


if __name__ == "__main__":
    main()
