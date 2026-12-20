"""Exhaustive checks of strip transport and the translated turn expansion."""
from itertools import product
from collections import Counter, defaultdict


def check(condition):
    if not condition:
        raise AssertionError("seam transfer failed")


def triangle(row):
    rows = [row]
    while len(row) > 1:
        row = [abs(a - b) for a, b in zip(row, row[1:])]
        rows.append(row)
    return rows


def path(rows):
    s = len(rows) - 1
    x = [0] * (s + 1)
    for t in range(s, 0, -1):
        a, b = rows[t-1][x[t]:x[t]+2]
        if sorted((a, b)) != [0, 1]:
            return None
        x[t-1] = x[t] + b
    return x


def bit(order, arg):
    return int(order >= 0 and order & arg == order)


def turns_and_projections(rows, x, counts):
    s = len(x) - 1
    left = [None] + [x[t-1] - x[t] for t in range(1, s + 1)] + [1]
    turns = [t for t in range(1, s + 1) if left[t] != left[t+1]]
    for t in turns:
        if t < s:
            opposite = x[t-1] + (1 if left[t] else -1)
            check(rows[t-1][opposite] == 1)
    for j in range(1, s + 1):
        terms = [t for t in turns if t >= j and (t-j) & x[t] == 0]
        check(len(terms) % 2 == rows[j-1][0] % 2)
        counts["seam reads"] += 1
    labels = [0]
    for g in rows[0]:
        labels.append(labels[-1] ^ (g % 2))
    terms = [(t, x[t]+t) for t in turns] + [(s+1, s)]
    c = labels[0] ^ (sum(bit(d, v) for d, v in terms) % 2)
    for width in (1, 2, 4, 8):
        for r in range(min(width, s + 2)):
            bank = Counter()
            for d, v in terms:
                if bit(d % width, (v-r) % width):
                    bank[d//width, (v-r)//width] += 1
            reduced = [key for key in bank if bank[key] % 2]
            for i in range(r, s + 2, width):
                h = (i-r)//width
                check(c ^ (sum(bit(d, v-h) for d, v in reduced) % 2) == labels[i])
                counts["projected labels"] += 1


def check_flows(rows, x, counts):
    s = len(x) - 1
    drivers = [row[0] for row in rows]
    marker = [1] * (s + 1)
    for t in range(s-1, -1, -1):
        marker[t] = marker[t+1] + 3 * drivers[t]
    # Take every completed run, including a possible initial one.
    runs, pending = [], []
    for t, value in enumerate(drivers):
        if value % 2:
            pending.append(t)
        elif pending:
            runs.append(pending)
            pending = []
    starts = [next(t for t in run if marker[t] % 2)
              for run in runs if any(marker[t] % 2 for t in run)]
    check(len(starts) >= len(runs)//2)
    incoming = defaultdict(set)
    contacts, events = set(), set()
    for start in starts:
        t, i = start, 0
        check(min(marker[t], 3*drivers[t]) % 2 == 1)
        check(marker[t+1] > 0 and marker[t+1] % 2 == 0)
        check(x[t] > 0)
        while i < x[t]:
            old = (t, i)
            check(rows[t][i] % 2 and t < s)
            if rows[t][i+1] % 2:
                i += 1
            else:
                t += 1
            check(i <= x[t])
            incoming[t, i].add(old)
        check(i > 0 and x[t+1] == i)
        contacts.add((t, i))
        v = rows[t][i-1]
        check(v % 2)
        tie = t + v - 1
        check(tie < s and x[tie+1] == i and rows[tie][i-1] == 1)
        if v == 1:
            events.add(("tie", t, i))
        else:
            check(rows[t+1][i-1] == v-1)
            events.add(("payment", t, i))
    check(not any((t, 0) in incoming for t in starts))
    check(len(events) == len(contacts))
    for (t, i), pred in incoming.items():
        if len(pred) == 2:
            a, b, c = rows[t-1][i-1:i+2]
            check(b % 2 and not a % 2 and not c % 2)
            check(i < x[t])
            if a or c:
                events.add(("payment", t-1, i if a else i+1))
            else:
                events.add(("split", t-1, i))
    check(len(starts) == len(events))
    counts["starts"] += len(starts)
    counts.update(k for k, t, i in events)


def exhaust():
    counts = Counter()
    for length in range(2, 10):
        for word in product(range(4), repeat=length):
            counts["cuts"] += 1
            rows = triangle(word)
            x = path(rows)
            if x is not None:
                counts["free routes"] += 1
                turns_and_projections(rows, x, counts)
                check_flows(rows, x, counts)
    print(dict(counts))


def hostile():
    gaps = [1, 1, 2, 4, 6, 8, 7, 11, 7, 6, 2, 3, 4, 5, 9]
    labels = [3 + 2*sum(gaps[:i]) for i in range(len(gaps)+1)]
    check(all(p % 6 in (1, 5) for p in labels[1:]))
    table = triangle(gaps)
    check([r[0] for r in table] == [1,0,1,0,1,0,0,0,0,1,0,0,0,0,2])
    x = [0] * len(gaps)
    for t in reversed(range(1, len(x))):
        i = x[t]
        x[t-1] = i + (table[t-1][i] < table[t-1][i+1])
    check([row[i] for row, i in zip(table, x)] == [6,4]+[3]*8+[2]*5)
    for start in (2, 5):
        t, i = start, 5
        check(table[t][4:6] == [1,3])
        visited = []
        while i < x[t]:
            visited.append((t, i))
            if table[t][i+1] % 2:
                i += 1
            else:
                t += 1
        check(visited[-1] == (5, 6) and (t,i) == (5, 7))
    check(table[4][5:8] == [0, 3, 0])


def truncations():
    checked = 0
    for x in range(-9, 10):
        for y in range(-9, 10):
            for d in range(1, 15):
                for width in (2, 4, 8):
                    hi, lo = divmod(x, width)
                    for h in range(d // width + 1):
                        j = h * width
                        full = sum(bit(k, x) * bit(d-k, y)
                                   for k in range(j, j+width)) % 2
                        check(full == bit(h, hi) * bit(d-j, lo+y))
                        checked += 1
    return checked


if __name__ == "__main__":
    exhaust()
    hostile()
    print("signed full blocks", truncations())
