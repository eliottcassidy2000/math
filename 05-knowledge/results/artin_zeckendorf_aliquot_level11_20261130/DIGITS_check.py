"""Finite checks for the Fibonacci shifts in DIGITS.md. Run with Python 3."""

from collections import Counter


def observations(modulus, period):
    """Hecke coefficient A_n and aliquot S_n in one proposed period."""
    previous, current, aliquot = 0, 1, 0
    coefficients, aliquots = [], []
    for _ in range(period):
        coefficients.append(current)
        aliquots.append(aliquot)
        previous, current = current, (-current - 3 * previous) % modulus
        aliquot = (3 * aliquot + 1) % modulus
    assert (previous, current, aliquot) == (0, 1, 0)
    return coefficients, aliquots


def fibonacci_cycle(modulus):
    previous, current = 0, 1
    cycle = []
    while True:
        cycle.append(previous)
        previous, current = current, (previous + current) % modulus
        if (previous, current) == (0, 1):
            return cycle


def check_seven():
    period = 48
    coefficients, aliquots = observations(7, period)
    readings = list(zip(aliquots, coefficients))
    counts = Counter(readings)
    assert Counter(counts.values()) == {1: 6, 2: 21}
    for n, observation in enumerate(readings):
        matches = {i for i in range(period) if readings[i] == observation}
        assert matches == {n, (7 * n + 30) % period}

    for shift in range(period):
        augmented = {(reading, coefficients[(n + shift) % period])
                     for n, reading in enumerate(readings)}
        assert len(augmented) == (27 if shift % 8 == 0 else 48)
    cycle = fibonacci_cycle(8)
    assert len(cycle) == 12
    assert all((value == 0) == (j % 6 == 0) for j, value in enumerate(cycle))
    print("Modulo 7: 6 singleton and 21 doubleton readings; all 48 shifts classified.")


def check_seven_lifts(depth):
    modulus, scale = 7 ** depth, 7 ** (depth - 1)
    period = 48 * scale
    coefficients, aliquots = observations(modulus, period)
    readings = list(zip(aliquots, coefficients))
    hist = Counter(readings)
    assert Counter(hist.values()) == {1: period - 42, 2: 21}
    ambiguous = [n for n, reading in enumerate(readings) if hist[reading] == 2]
    assert all((n + 1) % scale == 0 for n in ambiguous)
    shifts = (range(period) if depth == 2 else
              [0, 1, 7, 8, scale, 7 * scale, 8 * scale, 16 * scale])
    for shift in shifts:
        # A singleton stays unique. Only the 42 ambiguous phases need a probe.
        seen = {(readings[n], coefficients[(n + shift) % period]) for n in ambiguous}
        assert len(seen) == (21 if shift % (8 * scale) == 0 else 42)
    cycle = fibonacci_cycle(8 * scale)
    blind_step = 24 * 7 ** (depth - 2)
    assert all((weight == 0) == (j % blind_step == 0)
               for j, weight in enumerate(cycle))
    print(f"Modulo {modulus}: {period - 42} singletons and 21 doubletons;"
          f" {len(shifts)} shifts and {len(cycle)} Fibonacci positions checked.")


def check_eleven(depth):
    modulus = 11 ** depth
    period = 5 * modulus
    coefficients, aliquots = observations(modulus, period)
    assert len({(a, s % 11) for a, s in zip(coefficients, aliquots)}) == period
    assert all(len(set(coefficients[i::5])) == modulus for i in range(5))
    aliquot_period = 5 * 11 ** max(0, depth - 2)
    assert all(aliquots[i] == aliquots[i % aliquot_period] for i in range(period))
    assert len(set(aliquots)) == aliquot_period

    # Exhaust all shifts at r=1,2 and test all valuation classes at r=3.
    shifts = (range(period) if depth <= 2 else
              sorted({u * 11 ** j % period for j in range(depth + 1)
                      for u in (1, 2, 3, 4, 5, 17)} | {0}))
    for shift in shifts:
        seen = {(a, coefficients[(n + shift) % period])
                for n, a in enumerate(coefficients)}
        assert len(seen) == (modulus if shift % modulus == 0 else period)

    position_cycle = fibonacci_cycle(period)
    assert len(position_cycle) == 20 * 11 ** (depth - 1)
    assert all((weight % modulus == 0) == (j % (10 * 11 ** (depth - 1)) == 0)
               for j, weight in enumerate(position_cycle))
    print(f"Modulo {modulus}: all {period} phases, {len(shifts)} shifts,"
          f" and all {len(position_cycle)} Fibonacci positions checked.")


if __name__ == "__main__":
    check_seven()
    for b in (2, 3, 4, 5):
        check_seven_lifts(b)
    for r in (1, 2, 3):
        check_eleven(r)
