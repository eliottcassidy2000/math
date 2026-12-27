"""Exact controls for the two signed returns and their uniform halving bound."""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
from math import comb


def check(ok):
    if not ok:
        raise ArithmeticError("failed signed certificate")


def step(x, s):
    a = 3*x + s
    k = (a & -a).bit_length()-1
    return a >> k, k


A = ((-1,2),(-1,1))
B = ((1,1),(1,1),(1,2),(1,3),(-1,1))


def follow(x, word):
    path = [x]
    for s,v in word:
        x,k = step(x,s)
        if v != k:
            return None
        path.append(x)
    return path


def check_words():
    for w in (A,B):
        cost = sum(k for s,k in w)
        for x in range(1,8192,2):
            path = follow(x,w)
            check(bool(path) == ((x-7)%(2 << cost) == 0))
            if path:
                check((path[-1]-7)*(1 << cost) == 3**len(w)*(x-7))
        print("Return", follow(7,w), "cost",cost)
    check(Q(10,3)**4 < 125 < 2**7)
    check(3**17 < 2**27)
    for n in range(1,5):
        z = 7+66*2**(27*n)
        endpoints = set()
        for pos in combinations(range(4*n),n):
            w = sum((A if j in pos else B for j in range(4*n)),())
            endpoints.add(follow(z,w)[-1])
        check(endpoints == {7+66*3**(17*n)})
        print("n", n, "words", comb(4*n,n), "common output", endpoints.pop())


def bounds():
    inputs = [x for x in range(7,100,2) if x%3][:30]
    p = [Q(1)]
    for x in inputs:
        p.append(p[-1]*Q((3*x+1)**5, 256*x**5))
    check(inputs[-1] == 95 and p.index(max(p)) == 9)
    check(max(p) < Q(161,100) and p[-1] < Q(97,100))
    print("Thirty-input upper products: peak at 9 < 161/100, final < 97/100")
    times = []
    for x in [5]+inputs[:9]:
        z = x
        for m in range(1,41):
            z,_ = step(z,1)
            if z == 1:
                times.append((x,m))
                break
        check(z == 1)
    print("Plus hitting times", times)
    # Every simple equality cycle has length divisible by 5 and at most 25,
    # with minimum at most 31. Prune only by an upper bound on its unused tail.
    cycles = []

    def visit(path, prod):
        m = len(path)
        for s in (1,-1):
            x = path[-1]
            y,k = step(x,s)
            if y < path[0]:
                continue
            gain = prod*Q((3*x+s)**5,256*x**5)
            if y == path[0]:
                check(gain <= 1)
                if gain == 1:
                    cycles.append(path)
            elif y not in path and any(gain*p[r-m] >= 1 for r in range(5,26,5) if r>m):
                visit(path+(y,), gain)

    for x in [5]+inputs[:9]:
        visit((x,), Q(1))
    check(sorted(map(len,cycles)) == [5]*6+[10]*2)
    check(all((11,17) in zip(p,p[1:]+p[:1]) for p in cycles))
    print("Simple equality cycles, least vertex first")
    for path in sorted(cycles, key=lambda z: (len(z),z)):
        print(*path)


def height(r):
    w = "11"+"0"*r+"1010"
    n = len(w)
    out = [0]*(n+1)
    for i,b in enumerate(w):
        for j in range(i+1,n):
            out[i] |= 1 << j
        if b == '1':
            out[n] |= 1 << i
        else:
            out[i] |= 1 << n

    @lru_cache(None)
    def count(x,remain):
        if not remain:
            return 1
        pos = out[x] & remain
        return sum(count(i,remain^(1<<i)) for i in range(n+1) if pos>>i&1)

    return sum(count(i,((1 << (n+1))-1)^(1<<i)) for i in range(n+1))


if __name__ == "__main__":
    check_words()
    bounds()
    heights = [height(r) for r in range(0,8)]
    check(heights == [39]+[7+33*2**r for r in range(1,8)])
    print("Independent path counts r=0..7", heights)
