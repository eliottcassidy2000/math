"""Exact dyadic wall criterion. Run python3 -B gilbreath_dyadic_wall.py."""
from itertools import product
import numpy as np
from gilbreath_maximum_cuts import initial_gaps


def check(row, p):
    # row contains the first 3p entries of row p, cap two.
    j = next((i for i,b in enumerate(row) if b & 1),3*p)
    return all(row[i] == row[i+p] for i in range(j-p)), j


def controls():
    for p in (1,2,3,4):
        passed = failed = 0
        # Width twelve is shortened by checking one representative per even prefix.
        for j in range(3*p+1):
            for w in product((0,2),repeat=j):
                a = w+((1,)+(0,)*(3*p-j-1) if j < 3*p else ())
                predicted = check(a,p)[0]
                valid = True
                for i in range(3*p):
                    if i >= p and a[0]>1:
                        valid = False
                    a = tuple(abs(x-y) for x,y in zip(a,a[1:]))
                if predicted == valid:
                    passed += 1
                else:
                    failed += 1
        assert (failed == 0) == (p != 3)
        print("p successful failed",p,passed,failed)


def carry_pairs():
    tests = switches = 0
    for p in (1,2):
        for g in product(range(4),repeat=2*p+1):
            if not all((g[i]^g[i+p])%2 == 0 for i in range(p+1)):
                continue
            expected = ((g[0]^g[2*p]) >> 1)&1
            row = g
            for r in range(p):
                for j in range(p):
                    if r & j:
                        continue
                    x,y = row[j:j+2]
                    u,v = row[p+j:p+j+2]
                    assert (x^u)%2 == (y^v)%2 == 0
                    switched = ((x^y)&1) and ((x>y) != (u>v))
                    expected ^= int(switched)
                    switches += int(switched)
                row = tuple(abs(x-y) for x,y in zip(row,row[1:]))
            assert expected == ((row[0]^row[p]) >> 1)&1
            tests += 1
    print("carry tests, active flips",tests,switches)


def primes(max_p):
    g = initial_gaps(4*max_p)
    assert g[0]==1 and abs(g[0]-g[1]) <= 1
    b = g&1
    level = 0
    row = g
    print("p first_odd max_or_upper_bound lifted_pairs")
    for i in range(max_p.bit_length()):
        p = 1<<i
        while level < p and row.max() > 1:
            row = np.abs(np.diff(row))
            level += 1
        m = (b[:3*p]^b[p:4*p])
        nz = np.flatnonzero(m)
        j = int(nz[0]) if len(nz) else 3*p
        if level==p:
            a = row[:3*p]
            height = int(a.max())
            assert height <= 2 and check(a,p) == (True,j)
        else:
            # Leading row already binary in the whole surviving prefix.
            height = 1
        print(p,j,height,max(0,j-p))


if __name__=="__main__":
    controls()
    carry_pairs()
    primes(1<<19)
