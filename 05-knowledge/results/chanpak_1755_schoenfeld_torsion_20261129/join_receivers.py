"""Sieve every ordered join with strong components of order at most nine."""
import argparse
from functools import cache
from math import comb, gcd
from pathlib import Path

from fork_modules import covers
from packing_filter import TARGET


def reaches_all(rows):
    reached = 1
    while True:
        expanded = reached
        for i, row in enumerate(rows):
            if reached & (1 << i):
                expanded |= row
        if expanded == reached:
            return reached == (1 << len(rows)) - 1
        reached = expanded


def component_types(classes, n):
    types = set()
    for line in (classes / f"classes{n}.rows").read_text().splitlines():
        rows = tuple(map(int, line.split()))
        reverse = [((1 << n) - 1) ^ (1 << i) ^ row for i, row in enumerate(rows)]
        if not (reaches_all(rows) and reaches_all(reverse)):
            continue
        counts = covers(rows)
        values = tuple(sum(comb(q, r) * f for r, f in enumerate(counts, 1) if r <= q)
                       for q in range(1, 7))
        if gcd(*values) == 1:
            types.add(values)
    return types


def limits(profiles):
    return tuple((min(column), max(column)) for column in zip(*profiles))


def form(words):
    # F_r = sum_q (-1)^(r-q) binom(r,q) W(q), with W(0)=0.
    words = tuple(words)
    return tuple(sum((-1)**(r-q) * comb(r, q) * value
                     for r, value in enumerate(words, 1) if r >= q)
                 for q in range(1, 7))


def contains_zero(weights, box):
    low = sum(w * (lo if w >= 0 else hi) for w, (lo, hi) in zip(weights, box))
    high = sum(w * (hi if w >= 0 else lo) for w, (lo, hi) in zip(weights, box))
    return low <= 0 <= high


def run(chart_file, cases_file, nine_file):
    classes = Path(__file__).resolve().parents[3] / "session212" / "cycle-levels"
    bands = []
    for n in range(1, 9):
        types = component_types(classes, n)
        print("order", n, "eligible profiles", len(types))
        if types:
            bands.append((n, limits(types)))
    nine = sorted(set(tuple(map(int, line.split())) for line in nine_file.read_text().splitlines()))
    assert len(nine) == 30265
    for i in range(4):
        bands.append((9, limits(nine[i*len(nine)//4:(i+1)*len(nine)//4])))

    @cache
    def partitions(n, start):
        if not n:
            return [()]
        return [(i,) + rest for i in range(start, len(bands)) if bands[i][0] <= n
                for rest in partitions(n-bands[i][0], i)]

    @cache
    def box(partition):
        if not partition:
            return ((1, 1),) * 7
        current = ((1, 1),) + bands[partition[0]][1]
        return tuple((a*c, b*d) for (a,b), (c,d) in zip(current, box(partition[1:])))

    charts = {}
    for line in chart_file.read_text().splitlines():
        fields = line.split()
        if fields[0] == "profile":
            key = tuple(map(int, fields[1:5]))
            charts[key] = form(map(int, fields[5:11])), form(map(int, fields[11:17]))
    cases = compositions = survivors = 0
    for line in cases_file.read_text().splitlines():
        fields = line.split()
        if fields[0] != "open":
            continue
        *key, n, sign = map(int, fields[1:7])
        a, b = charts[tuple(key)]
        a, b = (sign-TARGET, *a), (-sign-TARGET, *b)
        relations = [a, b, tuple(x-y for x,y in zip(a,b))]
        relations.extend(tuple(v*x-u*y for x,y in zip(a,b))
                         for u,v in zip(a,b) if u or v)
        cases += 1
        for part in partitions(n, 0):
            compositions += 1
            if all(contains_zero(row, box(part)) for row in relations):
                survivors += 1
                print("survivor", key, n, sign, part)
    print("endpoint cases", cases, "compositions", compositions, "survivors", survivors)
    assert (cases, compositions, survivors) == (51, 148285, 0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("charts", type=Path)
    parser.add_argument("cases", type=Path)
    parser.add_argument("nine", type=Path, help="output of join_nine.cpp")
    args = parser.parse_args()
    run(args.charts, args.cases, args.nine)
