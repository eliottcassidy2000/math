"""Finite arithmetic for the Gilbreath prime-race and Collatz staircase proofs."""
from itertools import combinations, product
from math import gcd, prod


def chi(value):
    return (0, 1, 0, -1)[value % 4]


def check_residue_races():
    for count in range(1, 6):
        for primes in combinations((3, 7, 11, 19, 23), count):
            modulus = prod(primes)
            for shift, direction in ((0, 1), (2*modulus, -1)):
                score = sum(chi(shift+j) for j in range(1, modulus+1) if gcd(j, modulus) == 1)
                assert score == direction * 2**(count-1)
    print("Opposite discrepancies checked on all 31 nonempty products.")


def check_words():
    for word in product((0, 1), repeat=14):
        signs = [1]
        for gap in word:
            signs.append(signs[-1] * (-1)**gap)
        row = word
        for depth in range(len(word)):
            if not any(row) or all(row):
                period = 1 << depth.bit_length()
                assert word[period:] == word[:-period]
                assert signs[2*period:] == signs[:-2*period]
            row = [a ^ b for a, b in zip(row, row[1:])]
    print("Parity and sign period implications checked for all 16384 words of length 14.")


def step(value):
    return 3*value+1 if value % 2 else value//2


def check_cycle_bound():
    length = 1 << 20
    odd_steps = 405644
    assert 6**odd_steps < 2**length < 6**(odd_steps+1)
    power = 1 << (length-odd_steps)
    maximum = odd_steps * power // (3*(power - 3**odd_steps))
    assert maximum == 211485
    for start in range(2, maximum+1):
        value = start
        for _ in range(1000):
            value = step(value)
            if value < start:
                break
        assert value < start
    assert (step(1), step(4), step(2)) == (4, 2, 1) and length % 3
    print(f"No positive full Collatz period divides {length}. Descent checked through {maximum}.")


def check_lifts():
    for start in range(1, 129):
        orbit = [start]
        for _ in range(128):
            orbit.append(step(orbit[-1]))
        parity = [v % 2 for v in orbit]
        for i, value in enumerate(orbit):
            assert (value+1)**2 * 2**i <= 9 * (start+1)**2 * 3**i
            for period in (1, 2, 4, 8, 16):
                if i + period >= len(orbit):
                    continue
                difference = abs(value - orbit[i+period])
                assert difference > 0
                count = 0
                for a, b in zip(parity[i:], parity[i+period:]):
                    if a != b:
                        break
                    count += 1
                assert difference % (1 << (count//2)) == 0
    row = [1, 4] + [1, 2]*64
    for t in range(100):
        if t >= 2:
            assert row[0] == 2*(t % 2)
        row = [abs(a-b) for a, b in zip(row, row[1:])]
    print("Orbit comparisons and the halved-cycle obstruction checked.")


if __name__ == "__main__":
    check_residue_races()
    check_words()
    check_cycle_bound()
    check_lifts()
