"""Sharp four-winding agreement bound used in BOUNDS.md."""

from fractions import Fraction
from itertools import combinations, product
from math import factorial, gcd


def agreement(orders):
    return Fraction(gcd(*orders), max(orders))



def interval_covers():
    for p, lengths in ((13, (4,5,5)), (13, (5,5,5)), (17, (4,4,5,5)),
                       (17, (4,5,5,5)), (17, (6,7,7))):
        excess = sum(lengths) - p
        all_sites = (1 << p) - 1
        shifts = [[sum(1 << ((x+i) % p) for i in range(d)) for x in range(p)]
                  for d in lengths]
        count = 0
        for translated in product(*shifts[1:]):
            hits = shifts[0][0]
            for mask in translated:
                hits |= mask
            count += hits == all_sites
        assert count == factorial(len(lengths)+excess-1) // factorial(excess)
        print(f"intervals {lengths} mod {p}, excess {excess}, relative vectors {count}")


def main():
    interval_covers()
    # If the agreement reaches 5/12, two primitive triples have largest
    # entries at most 7 and 23. Their coprime gcds bound all four orders.
    candidates = set()
    for triple in combinations(range(1, 8), 3):
        if gcd(*triple) != 1:
            continue
        for factor in range(1, 24):
            scaled = tuple(factor * x for x in triple)
            for extra in range(1, 162):
                if extra not in scaled and gcd(extra, factor) == 1:
                    candidates.add(tuple(sorted((*scaled, extra))))

    upper = Fraction(5, 12)
    equality = []
    for orders in sorted(candidates):
        # For each omitted parent, all three others have to agree.
        omissions = [agreement(orders[:i] + orders[i+1:]) for i in range(4)]
        full = agreement(orders)
        for i, heavy in enumerate(orders):
            mass = sum(omissions) - omissions[i] - 2 * full
            assert mass <= upper
            if mass == upper:
                equality.append((orders, heavy))
    assert equality
    print(f"{len(candidates)} primitive quadruples, sharp upper bound {upper}")
    print("Equality cases (orders, heavy parent):", equality)


if __name__ == "__main__":
    main()
