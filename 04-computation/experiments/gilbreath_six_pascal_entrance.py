"""Hostile controls for late entry to height three. Finite integer replay only."""
from itertools import product
from math import comb


def D(w):
    return [abs(a-b) for a, b in zip(w, w[1:])]


def check(ok, *data):
    if not ok:
        raise AssertionError(data)


def audit(w, e, q, first=False):
    n = len(w)-1
    rows = [w]
    for _ in range(n):
        rows.append(D(rows[-1]))
    u = q+e
    check(rows[u-1] == [4]+[1]*(n-u)+[0], e, q, n, rows[u-1])
    check(rows[u] == [3]+[0]*(n-u-1)+[1], e, q, n)
    check(rows[-2] == [3,1] and rows[-1] == [2], e, q, n)
    if first:
        check(max(row[-1] for row in rows[:-1]) == 1, e, q, n)
    i, payments = 0, []
    for v in range(n-1, -1, -1):
        a, b = rows[v][i:i+2]
        check(a!=b, v, a, b)
        if min(a,b):
            payments.append((v+1,min(a,b)))
        i += int(b>a)
    early = [(1,2)] if e==1 else [(1,1),(2,1)]
    check(i == 1 and w[i] == 6 and payments[::-1] == early+[(u,1),(n,1)], e, q, n, i, payments)


def pattern(m, d):
    return [(comb(i,d)%2) ^ (i==m-1) for i in range(m)]


def lift(b, prefix):
    word = list(prefix)
    moves = list(reversed(b))[len(word)-1:]
    count = sum(moves)
    for bit in moves:
        if not bit:
            word.append(word[-1])
        else:
            v = word[-1]
            step = 1 if count==6-v or v==prefix[-1] else -1
            word.append(v+step)
            count -= 1
    check(word[-1]==6)
    return [2] + word[::-1]


def run():
    tested = solutions = lifted = matched = blocked = 0
    for m in range(3,14):
        found = {}
        for bits in product((0,1), repeat=m):
            row = [4]+list(bits)
            for d in range(m-2):
                tested += 1
                if row == [4]+[1]*(m-d-1)+[0]:
                    check(d not in found, m, d)
                    found[d] = row, list(bits)
                    solutions += 1
                row = D(row)
        for d in range(m-2):
            check(found[d][1]==pattern(m,d), m, d)
    for m in range(3,65):
        for d in range(m-2):
            b = pattern(m,d)
            ok = sum(b)>=5 and comb(m,d+1)%2==0
            possible = {6}
            for bit in b:
                possible = {z for v in possible for z in (v-bit,v+bit) if 1<=z<=6}
            check(ok == (1 in possible), m, d)
            if ok:
                audit(lift(b,[1]),1,d+1,True)
                lifted += 1
            else:
                blocked += 1
    prefix = [1,1,2,1,2,1,2,3]
    for d in range(8,65,8):
        q = 1 << d.bit_length()
        for h in (10,12):
            b = pattern(h*q,d)
            w = lift(b,prefix)
            audit(w,1,d+1,True)
            check(w[::-1][:len(prefix)]==prefix, d, h)
            check(w[1:d+2]==[6]*(d+1), d, h)
            matched += 1
    print("binary tests, unique words, lifts, rejected, matched prefixes",
          tested, solutions, lifted, blocked, matched)


if __name__=="__main__":
    run()
