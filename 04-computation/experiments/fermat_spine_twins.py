"""Exact controls for the Fermat spinor tree. Standard-library Python 3.10+."""
from fractions import Fraction
from itertools import product
from math import gcd


def check(ok):
    if not ok:
        raise ArithmeticError("failed tree control")


def run(word, pair=(1, 1)):
    """Coordinates (v,d), with u=v+d."""
    v, d = pair
    for letter in word:
        v, d = {"U": (v+d, d), "A": (v+d, 2*v+d), "B": (v, d+2*v)}[letter]
    return v, d


def words(depth):
    for size in range(depth+1):
        for letters in product("UAB", repeat=size):
            yield "".join(letters)


def reverse(word):
    return word[::-1].translate(str.maketrans("UB", "BU"))


def first_letters(v, d, count):
    # Exact inverse descent. Compress long U,B runs while keeping the prefix.
    if not count:
        return ""
    kept = ""
    while v != d:
        check(v > 0 and d > 0 and d % 2 == 1)
        if v > d:
            length = (v-1)//d
            v -= length*d
            letter = "U"
        elif d > 2*v:
            length = (d-1)//(2*v)
            d -= 2*length*v
            letter = "B"
        else:
            v, d = d-v, 2*v-d
            length, letter = 1, "A"
        kept = (letter*min(count, length)+kept)[:count]
    check(v == 1)
    return kept


def triple(v, d):
    u = v+d
    return u*u-v*v, 2*u*v, u*u+v*v


def tree():
    seen = set()
    for word in words(7):
        v, d = run(word)
        e = 2*v+d
        check(gcd(e, d) == 1 and e > d and e % 2 == d % 2 == 1)
        check((v, d) not in seen)
        seen.add((v, d))
        check(first_letters(v, d, len(word)+1) == word)
        w, f = run(reverse(word))
        check(2*w+f == e and (d*f + 2*(-1)**word.count("A")) % e == 0)
        a, b, c = triple(v, d)
        check(triple(b, d*d) == (a*a, 2*b*c, b*b+c*c))
    print("tree and word reversal",len(seen))


def force_prefix(word, h):
    # P=257. Independently solve the lifting step by powering in 1+3Z.
    p, d, t = 257, 3**256, 1 << h
    H = d**t
    endpoints = [run(reverse(word), end) for end in ((1,0),(0,1))]
    lo, hi = sorted(Fraction(f,2*w+f) for w,f in endpoints)
    s = int((lo+hi)*H/2)
    while gcd(s,6) != 1:
        s += 1
    sign = 1 if s%3 == 2 else -1
    base = 2*sign*pow(s,-1,H) % H
    # (1+3z)^(H/3)=1 mod H follows by repeated cubing.
    r = pow(base,pow(t,-1,H//3),H)
    e = r + H*((3-r)*pow(H,-1,2*p) % (2*p) + 2*p)
    E = e**t
    check(d%p == 1 and e%(2*p) == 3 and gcd(e,d) == 1)
    check(E%p == pow(3,t,p) and H%p == 1)
    check((s*E-2*sign)%H == 0)
    check(lo < Fraction(s*E-2*sign,H*E) < hi)
    check(first_letters((E-H)//2, H, len(word)) == word)


def reset(v,d,p,limit):
    r = next(j for j in range(limit+1) if gcd(d+2*j*v,p) == 1)
    d = (d+2*r*v)%p
    s = (1-v)*pow(d,-1,p)%p
    v = (v+s*d)%p
    t = (1-d)*pow(2,-1,p)%p
    check((v,(d+2*t*v)%p) == (1,1))


def modular():
    p = 257
    monomials = {pow(2,j,p) for j in range(16)}
    pairs = {(a+b)%p for a in monomials for b in monomials} - monomials - {0}
    good = hits = merged = 0
    for v,d in product(range(p), repeat=2):
        if not (v or d):
            continue
        reset(v,d,p,1)
        e = (2*v+d)%p
        z = pow(e*d,8,p)  # D=4
        good += (z in pairs and z*z%p in monomials)
        hits += z*z%p == p-8
        merged += (e*e%p == 9 and d*d%p == 1)
    check((good,hits,merged) == (32768,4096,4))
    print("P=257 successful spinors, oriented, one-step coalescence",good,hits,merged)
    p = 2**32+1
    for v,d in [(1,641),(1,6700417),(1,0),(3,5),(0,1)]:
        reset(v,d,p,2)
    for word in words(7):
        reset(*run(word),p,2)


def collapse():
    for n in range(1,9):
        k = 1 << n
        p, i = (1 << k)+1, 1 << (k//2)
        one = {pow(2,j,p) for j in range(2*k)}
        two = {(a+b)%p for a in one for b in one} - one - {0}
        actual = {z for z in two if z*z%p in one}
        predicted = {(i+1)*x%p for x in one}
        if n == 1:
            check(not actual and predicted == one)
            print("P=5 exceptional unit group")
            continue
        if n == 2:
            check(3 in actual and 3 == 4*(1+i)%p)
            check(actual == predicted)
        else:
            check(actual == predicted and len(actual) == 2*k)
        x = pow(3,1 << (k-n-2),p)
        check((x in actual) == (n <= 4))
        if n == 5:
            check(65537 in actual and 65537**2%p == 1 << 17)
        print("n, actual count, predicted count, base 3",n,len(actual),len(predicted),x in actual)


if __name__ == "__main__":
    tree()
    for prefix in words(3):
        for h in range(3):
            force_prefix(prefix,h)
    print("forced prefixes",40*3)
    modular()
    collapse()
