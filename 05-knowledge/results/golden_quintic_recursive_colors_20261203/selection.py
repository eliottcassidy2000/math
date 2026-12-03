"""Verify a characteristic selector and evaluate the Dickson trace on a cached ABC row."""
from functools import lru_cache
from itertools import permutations
from math import gcd, prod

from colors import RULE, prefix_counts

# In the free integral algebra Z[x]/(x^5-5x^3+5x-3), record increasing coefficients.
X = (0,1,0,0,0)
ONE = (1,0,0,0,0)


def multiply(a,b):
    coeff = [0]*9
    for i,ai in enumerate(a):
        for j,bj in enumerate(b):
            coeff[i+j] += ai*bj
    for i in range(8,4,-1):
        t = coeff[i]
        coeff[i-2] += 5*t
        coeff[i-4] -= 5*t
        coeff[i-5] += 3*t
    return tuple(coeff[:5])


def shift(a, constant):
    return (a[0]+constant,*a[1:])


def norm(a):
    column = a
    columns = []
    for _ in range(5):
        columns.append(column)
        column = multiply(column,X)
    total = 0
    for perm in permutations(range(5)):
        inversions = sum(perm[i] > perm[j] for i in range(5) for j in range(i+1,5))
        total += (-1)**inversions * prod(columns[j][perm[j]] for j in range(5))
    return total


def characteristic_test():
    d0,d1 = shift(ONE,1), X
    for _ in range(2,8):
        step = multiply(X,d1)
        d0,d1 = d1, tuple(a-b for a,b in zip(step,d0))
    assert d1 == (-6,3,3,-1,0)
    x2 = multiply(X,X)
    n1 = norm(shift(multiply(x2,x2),-2))
    n2 = norm(shift(multiply(d1,d1),1))
    assert (n1,n2,gcd(n1,n2)) == (23*113,710770,113)
    def constraint(p,x):
        return ((x**5-5*x**3+5*x-3)%p, (x**4-2)%p,
                ((-x**3+3*x*x+3*x-6)**2+1)%p)
    assert [a for a in range(113) if constraint(113,a)==(0,0,0)] == [66]
    assert constraint(23,8) == (0,0,10)
    assert (pow(66,56,113),pow(66,16,113),pow(66,28,113)) == (112,16,15)
    # A route of odd length back to zero is the first odd return in the step graph.
    step = pow(66,28,113)
    reached = {0}
    for length in range(1,16):
        reached = {(x+d)%113 for x in reached for d in (1,-1,step,-step)}
        if length%2:
            assert (0 in reached) == (length == 15)


MOD = 113
TRANSFER = (66,MOD-1,1,0)
IDENTITY = (1,0,0,1)
EMPTY = ((0,0,0), IDENTITY)


def join(left,right):
    (u,m),(v,n) = left,right
    a,b,c,d = m
    e,f,g,h = n
    return (tuple(x+y for x,y in zip(u,v)),
            tuple(x % MOD for x in (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)))


@lru_cache(None)
def block(letter,depth):
    if depth == 0:
        return tuple(int(k==letter) for k in "ABC"), TRANSFER
    record = EMPTY
    for child in RULE[letter]:
        record = join(record, block(child,depth-1))
    return record


def fold(n):
    if n < 0:
        raise ValueError("Use a nonnegative prefix length.")
    def read(letter,depth,remaining):
        record = block(letter,depth)
        if remaining == sum(record[0]):
            return record
        if remaining == 0:
            return EMPTY
        acc = EMPTY
        for child in RULE[letter]:
            count = min(remaining,sum(block(child,depth-1)[0]))
            acc = join(acc,read(child,depth-1,count))
            remaining -= count
            if not remaining: break
        return acc
    depth=0
    while sum(block("C",depth)[0]) < n:
        depth+=1
    return read("C",depth,n)


def check():
    characteristic_test()
    earlier, current = 2,66
    for n in range(257):
        counts,mat = fold(n)
        assert counts == prefix_counts(n)
        assert (mat[0]+mat[-1]) % MOD == earlier
        earlier,current = current,(66*current-earlier)%MOD
    for n,wanted in [(5,3),(7,15),(15,18),(112,60),(113,66)]:
        counts,mat = fold(n)
        assert (mat[0]+mat[-1])%MOD==wanted
        print(n, counts, wanted)
    assert fold(19)[1] == (112,0,0,112)
    assert fold(38)[1] == IDENTITY
    print("Common characteristic 113, unique field root 66, its ordinary order 112, seventh Dickson trace 15.")


if __name__ == "__main__":
    check()
