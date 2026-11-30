"""The finite exceptions in the ternary-descent obstruction."""

from math import isqrt


def two_powers(p):
    subgroup = {1}
    x = 2
    while x not in subgroup:
        subgroup.add(x)
        x = 2 * x % p
    return subgroup


def main():
    exceptional = []
    for p in range(7, 79, 2):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        group = two_powers(p)
        if len(group) == p - 1:
            continue
        sign = 1 if p % 3 == 1 else -1
        t = (p - sign) // 3
        top = (p + 1) // 2

        def ascent(x):
            return ((3 * x + sign) * pow(x + 1, -1, p)) % p in group

        failures = [y for y in range(1, t + 1) if not ascent(y - 1)]
        if len(failures) < 2:
            assert not ascent(top - 2) and not ascent(top - 1)
            exceptional.append(p)
        print(p, (p - 1) // len(group), failures[:2])
    assert exceptional == [7, 17]


if __name__ == "__main__":
    main()
