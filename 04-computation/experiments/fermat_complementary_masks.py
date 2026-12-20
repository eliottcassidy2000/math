"""Complementary divisor reciprocity and one sharp four-bit mask."""
from math import prod

from fermat_phase_corrections import FACTORS, certify, check


def floor_sum(count, modulus, step, offset):
    """Sum floor((step*i+offset)/modulus) for 0 <= i < count."""
    total = 0
    while True:
        a, step = divmod(step, modulus)
        b, offset = divmod(offset, modulus)
        total += a * count * (count - 1) // 2 + b * count
        # Transpose the lattice points below the remaining line.
        count, offset = divmod(step * count + offset, modulus)
        if count == 0:
            return total
        modulus, step = step, modulus


def moment(d, A):
    return floor_sum(A // 2, 4 * A, 2 * d, d + 2 * A) & 1


def direct(d, A):
    result = 0
    for j in range(1, (d + 1) // 2, 2):
        x = (j * A) % d
        result ^= min(x, d - x) & 1
    return result


def check_reciprocity():
    for b in range(1, 11):
        A = 1 << b
        for d in range(1, 2049, 16):
            e = pow(d, -1, 8 * A)
            expected = sum((d*j + 2*A) // (4*A) for j in range(1, A, 2)) & 1
            check(direct(d, A) == expected == moment(d, A) == moment(e, A))
    print("small signed-intersection tests", 1280)


def check_fermat_pairs():
    for n in range(5, 9):
        k = 1 << n
        d, e = FACTORS[n]
        certify(d)
        certify(e)
        check(prod((d, e)) == (1 << k) + 1)
        odd = []
        for b in range(1, k // 2 + 1):
            A = 1 << b
            check(moment(d, A) == moment(e, A))
            if moment(d, A):
                odd.append(b)
        print("index, reduced lags, nonzero common contributions", n, k // 2, len(odd))
        if n == 5:
            check(odd)
            print("F5 nonzero lags", odd)



def count_face(step, bound, mask):
    # Multiples of step, excluding 0, run through step*j with 1 <= j < bound.
    # Full cycles modulo width see each low word once, so their parity
    # vanishes as at least one bit is free.
    width = 1 << mask.bit_length()
    check(mask.bit_count() == 4 < mask.bit_length())
    # 1 mod 4 steps force j = 1 mod 4 when both lowest bits are zero.
    check(step % 4 == 1 and mask & 3 == 3)
    return sum(((step * j - 1) & mask) == 0
               for j in range(1, (bound - 1) % width + 1, 4)) & 1


def check_four_bit_masks():
    for h in range(5, 8):
        A = 1 << h
        for m in range(1, 2 * A, 2):
            d = 1 + A * m
            e = pow(d, -1, 2 * A * A)
            check(count_face(d, e, 3 + A + A*A) == (m % 8 == 5))
    for n in range(5, 9):
        d, e = FACTORS[n]
        A = (d - 1) & (1 - d)
        mask = 3 + A + A*A
        left, right = count_face(d, e, mask), count_face(e, d, mask)
        check(left == ((d - 1) // A % 8 == 5))
        check(right == ((e - 1) // A % 8 == 5))
        if n == 6:
            check(left == right)
            mask = 3 + A + 2*A*A
            left, right = count_face(d, e, mask), count_face(e, d, mask)
        check(left != right)
        print("index, odd four-bit mask, degree", n, mask, (1 << n) - 4)


if __name__ == "__main__":
    check_reciprocity()
    check_fermat_pairs()
    check_four_bit_masks()
