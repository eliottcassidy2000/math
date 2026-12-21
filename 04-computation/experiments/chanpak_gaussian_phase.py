"""Congruence certificates for the Chan-Pak ladder on a=11+10t."""

from petersen_twelve_rooted_cubics import (
    MASKS, SPLITS, coefficients, collisions, evaluate, pooled, require, signs, spectrum,
)


def orbit(m):
    t, seen = 5 % m, set()
    while t not in seen:
        yield t
        seen.add(t)
        t = (81*t+104) % m


def pooled_ok(winners, m):
    return all(len({evaluate(row, t) % m for row in winners}) == 12
               for t in orbit(m))


def order(x, p):
    return next(i for i in range(1, p) if pow(x, i, p) == 1)


def main():
    data = {m: [coefficients(signs(m), w) for w in SPLITS] for m in MASKS}
    # For all h>=1 the representative t=23 works mod 81, since 2 is a unit.
    require((81*5+104) % 81 == 23 and not collisions(data, 23, 81), "mod 81")
    for m in (3, 9, 27):
        require(spectrum(data[5], 8, 23, m) == spectrum(data[40], 8, 23, m), m)
    print("mod 81 spectra for the two masks at the exceptional split")
    print([spectrum(data[m], 8, 23, 81) for m in (5, 40)])
    # The winner formula is for t>=1. Evaluate its polynomial also on residue 0.
    winners = [max(pooled(data[m]), key=lambda row: row[::-1]) for m in MASKS]
    require(all(all(c % 2 == 0 for c in row) for row in winners), "denominator")
    require([m for m in range(2, 113) if pooled_ok(winners, m)] == [112], "minimum")
    print("pooled residues at modulus 112")
    for t in orbit(112):
        print(t, [evaluate(row, t) % 112 for row in winners])
    diff = tuple((x-y)//2 for x, y in zip(winners[MASKS.index(40)], winners[MASKS.index(41)]))
    require(diff == (-46, -88, -42, 0), diff)
    print("orders of 9", [(p, order(9, p)) for p in (5, 7, 17, 61, 73)])
    require(sum(9**j for j in range(5)) == 11**2 * 61 and 9**2-9+1 == 73, "phase")


if __name__ == "__main__":
    main()
