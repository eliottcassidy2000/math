"""Check the phase-rank certificate, using exact binary linear algebra."""
from math import isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("failed phase test")


def rank(rows):
    basis = {}
    for v in rows:
        while v:
            p = v.bit_length()
            if p not in basis:
                basis[p] = v
                break
            v ^= basis[p]
    return len(basis)


def code(n):
    ans = 0
    for i in range(3):
        ans |= (n & 1) << i
        n = (3*n+1)//2 if n & 1 else n//2
    return ans


def check_word(labels, p):
    row = [1 << code(x) for x in labels]
    for d in range(p):
        row = [a ^ b for a, b in zip(row, row[1:])]
        offset = p-1-d
        js = [j for j in range(offset+1) if j & offset == j]
        witnesses = [rank(row[i::p]) for i in range(p)]
        for r in range(p):
            bank = [(r+j) % p for j in js]
            check(rank(val for i in bank for val in row[i::p]) == 7)
        check(sum(witnesses) >= 7*(1 << bin(d).count("1")))


def main():
    check(sorted(code(n) for n in range(8)) == list(range(8)))
    for p in (1, 2, 4, 8, 16):
        for offset in range(p):
            word = [5]*offset + [v for j in range(8) for v in [j]*p]
            check_word(word, p)
    # Sharp scalar support for a step, including all d < p.
    for p in (1, 2, 4, 8, 16, 32, 64):
        row = [0]*p+[1]*p
        for d in range(p):
            row = [a ^ b for a, b in zip(row, row[1:])]
            check(len({i % p for i, x in enumerate(row) if x}) == 1 << bin(d).count("1"))
    limit = 100000
    sieve = bytearray([1])*(limit+1)
    for k in range(2, isqrt(limit)+1):
        if sieve[k]:
            sieve[k*k::k] = bytes(len(sieve[k*k::k]))
    labels = [(int(q % 3 == 1) | (((q-1)//2 % 4) << 1))
              for q in range(5, limit+1) if sieve[q]]
    blocks = len(labels)//512
    misses=[]
    for i in range(blocks):
        for p in (1, 2, 4, 8, 16):
            word = labels[i*512:(i+1)*512]
            missing=[(r, sorted(set(range(8))-set(word[r::p]))) for r in range(p)
                     if len(set(word[r::p]))<8]
            if missing:
                for r, absent in missing:
                    v = [1 << code(t) for t in word[r::p]]
                    check(rank(a ^ b for a,b in zip(v,v[1:])) == 7-len(absent))
                misses.append((i,p,missing))
            else:
                check_word(word, p)
    check([i for i,p,m in misses if p==16] == [*range(1,10),11,12,13,15,16,17])
    check(len(misses)==15)
    print("incomplete block-width pairs", len(misses))
    print("31 synthetic alignments, 127 sharp scalar rows,", blocks, "prime blocks")


if __name__ == "__main__":
    main()
