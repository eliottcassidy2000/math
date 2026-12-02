"""Sharp four-winding agreement bound used in BOUNDS.md."""

from fractions import Fraction
from itertools import combinations
from math import gcd


def agreement(orders):
    return Fraction(gcd(*orders), max(orders))


def main():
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
