"""Actual odd Collatz edges and the 3-anchored minor. Requires PARI/GP."""
from itertools import product
from math import gcd, prod

from fermat_height_labels import certificate_run, odd_sign, dot, check, rank
from fermat_partial_height import FACTORS, certify, odd_bit


def odd_step(x):
    a = 3*x+1
    return a//(a & -a)


def build(ps):
    P = prod(ps)

    def bits(x):
        return sum(odd_sign(x, p) << i for i, p in enumerate(ps))

    lam = bits(3)
    check(dot(lam, lam))

    def hit(x, y):
        if gcd(x*y, P) != 1:
            return None
        v, w = bits(x), bits(y)
        return dot(v, w) ^ (dot(v, lam) & dot(w, lam))

    return hit


def count_edges(ps):
    lam = [odd_bit(3, p) for p in ps]
    a = prod((p-3)//2 for p in ps)
    b = prod(((1-2*v)*(p-1)//2 - 1) for v, p in zip(lam, ps))
    total = prod(p-2 for p in ps)
    return (2*total-3*a+b)//4


def adjacent_counts():
    # Auxiliary squarefree products with all local -1,2 square
    # and an odd number of negative 3 signs.
    for ps in ([17], [17,97], [17,41,113]):
        hit = build(ps)
        m = prod(ps)
        direct = sum(bool(hit(x, x+1)) for x in range(m))
        check(direct==count_edges(ps))
        print("direct eligible hits", m, direct)


def gram_tests(facts):
    def trajectory(z):
        result = []
        while z != 1:
            check(z not in result and len(result) < 1000)
            result.append(z)
            z = odd_step(z)
        return result

    def ranks(labels):
        profile = []
        for ps in facts.values():
            check(all(gcd(v, prod(ps))==1 for v in labels))
            hit = build(ps)
            rows = [sum(hit(x,y) << j for j,y in enumerate(labels)) for x in labels]
            profile.append(rank(rows))
        return profile

    goal = [len(ps)-1 for ps in facts.values()]
    check(goal==[1,1,1,1,2,3,4])
    for x in range(1, 27, 2):
        check(ranks(trajectory(x))!=goal)
    path = trajectory(27)
    check(path[:8]==[27,41,31,47,71,107,161,121])
    check(ranks(path[:6])!=goal)
    window = [2**(5-i)*3**i-1 for i in range(1,5)]
    check(path[3:7]==window)
    check(ranks(window)==ranks(path)==ranks(trajectory(631))==goal)
    check(ranks([631,533,11,5])==goal)
    print("least simultaneous full-rank seed 27, window", window, goal)


def early():
    facts = certificate_run()
    gram_tests(facts)
    hits = [build(ps) for ps in facts.values()]
    first = [next(x for x in range(1, 632, 2) if test(x, odd_step(x))) for test in hits]
    check(first==[15,13,7,89,17,13,11])
    print("least odd seeds", first)

    def common(pair, odds=True):
        return next(x for x in range(1, 1895, 2 if odds else 1)
                    if all(test(*pair(x)) for test in hits))

    check(common(lambda x:(x, odd_step(x)))==631)
    check(common(lambda x:(x, 3*x+1), False)==631)
    check(common(lambda x:(x, 2*x+1))==473)
    check(common(lambda x:(x, x+1))==1893)
    check(odd_step(631)==947)

    def compact(test):
        for h in range(2, 32):
            for a in range(1, h):
                b = h-a
                if gcd(a,b)==1 and test(a*b,h*b):
                    return a,b

    check(list(map(compact, hits))==[(1,5),(1,5),(1,7),(1,29),(4,13),(1,7),(1,5)])
    print("common odd edge 631 -> 947, common near doubling 473 -> 947")
    x = 631
    while x != 1:
        y = odd_step(x)
        print(x, y, ''.join(str(test(x,y)) for test in hits))
        x = y


def partial():
    # The tuple (p, r, m) represents x = r mod p and m*x = 1 mod P/p.
    certify()
    used = set()
    for n, ps in FACTORS.items():
        k = 1 << n
        candidates = []
        for p in ps:
            quotient, rem = divmod(1+pow(2,k,p*p), p)
            check(rem==0 and 0<quotient<p)
            branch = odd_bit(3,p)
            for m in ([13,22] if branch else [1]):
                if branch:
                    t = m if m==13 else 11
                    sign = odd_bit(1+pow(2,k,t), t)
                    check(sign == (m==22 and n%2==0))
                    if sign==odd_bit(m,p):
                        continue  # need a nonsquare Jacobi sign modulo the cofactor
                    check(m+3 in (4**2,5**2))
                for r in range(1,32):
                    a,b = odd_bit(r,p),odd_bit(3*r+1,p)
                    if (a^b if branch else a & b):
                        candidates.append((m,r,p))
                        break
        m,r,p=min(candidates)
        used.add(m)
        print("partial lift",n,ps.index(p)+1,r,m)
    check(used=={1,13,22})


def pattern_controls():
    # Existence of local sign strings for 12-step words.
    # Check the size bound for the worst k at n=33, and the no-collision
    # bound on all exponents obtained at 12 steps by removing 1 or 2 bits.
    pmin = (1<<35)+1
    check((12*(1<<13))**2 < pmin and (1<<13)*13 < pmin//4)
    for steps in product([1,2], repeat=12):
        for i in range(12):
            a, power = 0,1
            for j in range(i,12):
                a, power = 3*a+power, power<<steps[j]
                check(0<a<4**(j+1-i)<pmin)
    print("4096 branch words, every consecutive segment")


if __name__ == "__main__":
    adjacent_counts()
    pattern_controls()
    partial()
    early()
