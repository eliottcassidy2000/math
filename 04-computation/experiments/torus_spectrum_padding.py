"""Check the finite constants in the stable free-register spectrum theorem."""
from collections import defaultdict
from torus_fixed_spectrum import B0, V, RADIUS, original, alphabet

G, F, _, Q, _, T, _ = original()
BOUND = (V-B0+RADIUS)//20


def products(a, b):
    x = 1
    while x <= BOUND:
        y = x
        while y <= BOUND:
            yield y
            y *= b
        x *= a


def matches(left, right, k):
    mod = 1 << k
    table = defaultdict(list)
    for x in left:
        table[x % mod].append(x)
    return [x*y for y in right for x in table[G*pow(y, -1, mod) % mod]
            if x*y <= BOUND]


def check():
    catalog = alphabet()
    assert G == 65**38 and T == 0 and Q % 61 == 18
    assert V-13*G > 62*(1 << 663)
    assert BOUND < 1 << 665
    assert (V-13*G)*2**11 > 62*976*BOUND
    for g, f in catalog:
        dyadic = f & -f
        assert dyadic**4*g**3 >= f**3
        assert f <= 976
    left = list(products(5, 19))
    right = list(products(23, 65))
    assert matches(left, right, 27) == [G]
    assert sorted(matches(left, right, 26)) == sorted([G, 5**66*19**2*23**40])
    print("odd product lists", len(left), len(right), "only G survives 27 bits")
    assert 3*(46-11) > 4*26
    assert F*2**11 > 976*BOUND
    assert F*2**10 <= 976*BOUND
    assert F*2**10 < 1 << 675
    records = []
    for d in range(11):
        U = 2**d*(V-13*G)+13*G
        center = U-V+B0
        q = Q*2**d*pow(G//65, -1, 976) % 976
        for p in catalog[65, 976].get(q, ()):
            records.append((d, p, q))
            tol = RADIUS + 10**6*G
            assert ((center+tol)*976 < p*U or
                    (center-tol)*976 > (p+65)*U)
    print("first-letter candidates (d,P,Q), all excluded", sorted(records))


if __name__ == '__main__':
    check()
