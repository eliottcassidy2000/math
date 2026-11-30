"""Finite controls for the factor obstruction and Paley torus in LINKS.md."""
from fractions import Fraction
from itertools import combinations, product


def check(predicate, message):
    if not predicate:
        raise ValueError(message)


def is_local_norm(value, prime):
    """Residue 0 passes at every finite depth. Input is a reduced residue."""
    if value == 0:
        return True
    order = 0
    while value % prime == 0:
        value //= prime
        order += 1
    if prime == 7:
        return order % 2 == 0
    return pow(value, 5, 11) == 1


def check_local():
    squares = {x*x % 11 for x in range(11)}
    split_survivors = [u for u in range(11) if (u-1) % 11 in squares and (2*u+1) % 11 in squares]
    upper = [(2*u*u-u+1) % 11 for u in split_survivors]
    check(split_survivors == [1,2,4,5] and upper == [2,7,7,2], "factor sieve")
    print(f"Lower factor survivors mod 11: {split_survivors}; upper residues {upper}.")
    for prime, base_period in [(7,3), (11,10)]:
        for depth in range(1, 5):
            period = base_period * prime**(depth-1)
            modulus = prime**depth
            count = 0
            for j in range(1, period+1):
                u = pow(2,j-1,modulus)
                E = 2*u*u-u
                if all(is_local_norm((E+sign) % modulus,prime) for sign in (-1,1)):
                    count += 1
            if prime == 11:
                expected = Fraction(1,5) + Fraction(1,period)
            elif depth == 1:
                expected = 1
            else:
                odd = sum(6*7**(depth-2-v) for v in range(0,depth-1,2))
                expected = Fraction(2,3) - Fraction(odd,period)
            ratio = Fraction(count,period)
            check(ratio == expected, f"local density at {modulus}")
            print(f"Direct two-endpoint test modulo {modulus}: {ratio}.")


def check_prime_table():
    bad = []
    for p in (2,3,5,7,11,13,17,19,23,29,31,37,41):
        sq = {x*x % p for x in range(p)}
        solutions = [u for u in range(p) if {(u-1)%p,(2*u+1)%p,(2*u*u-u+1)%p} <= sq]
        if not solutions:
            bad.append(p)
    check(bad == [3,11], "three-square primes")
    print("Obstructing three-square primes below 43:",bad)


def check_torus():
    positive = {1,2,4}
    def sign(a,b):
        return 1 if (b-a) % 7 in positive else -1
    def curl(triple):
        a,b,c = triple
        return sign(a,b) + sign(b,c) + sign(c,a)

    faces = set()
    for t in range(7):
        for a,b in [(1,3), (2,3)]:
            face = t,(t+a)%7,(t+b)%7
            check(abs(curl(face)) == 3, "face curl")
            faces.add(tuple(sorted(face)))
    cyclic = {face for face in combinations(range(7),3) if abs(curl(face))==3}
    check(len(faces)==14 and faces==cyclic,"Paley torus triangles")
    edges = set(combinations(range(7),2))
    orbit = {tuple(sorted((b,(a+b)%7))) for b in range(7) for a in positive}
    check(orbit==edges and len(edges)==21,"affine edge orbit")
    coords = {((a+2*b)%7,(a+b)%3) for a,b in product(range(21), repeat=2)}
    check(len(coords)==21,"degree-three torus covering")
    print("Paley orbit has 21 edges, 14 triangular curls have magnitude 3, the potential cover has 21 vertices.")


if __name__ == "__main__":
    check_prime_table()
    check_local()
    check_torus()
