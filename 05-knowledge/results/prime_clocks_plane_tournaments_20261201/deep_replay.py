"""Exact autocorrelation certificates for the remaining prime-power clocks."""

from math import isqrt


def divisors_prime(n):
    result = []
    for q in range(2, isqrt(n) + 1):
        if n % q == 0:
            result.append(q)
            while n % q == 0:
                n //= q
    if n > 1:
        result.append(n)
    return result


def signed(u, n):
    return min(u % n, -u % n)


def census(p, k):
    n = p**k
    group_size = (n - n // p) // 2
    factors = divisors_prime(group_size)
    generator = next(r for r in range(2, n) if r % p and
                     all(signed(pow(r, group_size // q, n), n) != 1 for q in factors))
    mask = bytearray()
    x = 1
    for _ in range(group_size):
        mask.append(2 * p * min(x, n - x) < n)
        x = (x * generator) % n
    mask_size = sum(mask)
    if signed(x, n) != 1 or mask_size != group_size // p:
        raise AssertionError("Incorrect signed-unit group or mask size")

    # Coefficient of X^i in f(X)f(X^-1) modulo X^g-1 counts one pair overlap.
    # Base-256^width integer multiplication is exact with no coefficient carries.
    width = (mask_size.bit_length() + 7) // 8
    digits = (bytes(width), bytes([1]) + bytes(width - 1))

    def pack(values):
        return int.from_bytes(b"".join(digits[v] for v in values), "little")

    reverse = mask[:1] + mask[:0:-1]
    raw = (pack(mask) * pack(reverse)).to_bytes(2 * width * group_size, "little")
    coefficients = [int.from_bytes(raw[i:i + width], "little")
                    for i in range(0, len(raw), width)]
    parent_step = group_size // p
    smallest = mask_size
    largest = 0
    for i in range(group_size):
        h = coefficients[i] + coefficients[group_size + i]
        if i % parent_step == 0:
            if h != (mask_size if i == 0 else 0):
                raise AssertionError("Incorrect overlap on a parent fiber")
        else:
            smallest = min(smallest, h)
            largest = max(largest, h)
    lower_margin = (3 * p - 4) * smallest - mask_size
    upper_margin = mask_size - 2 * largest + smallest
    print(p, k, group_size - p, mask_size, smallest, largest, lower_margin, upper_margin,
          flush=True)
    if min(lower_margin, upper_margin) <= 0:
        raise AssertionError("Overlap gate failed")


def main():
    print("p k different-parent-ratios mask min max lower-margin upper-margin", flush=True)
    for p in range(11, 97, 2):
        if divisors_prime(p) == [p]:
            census(p, 3)
            if p < 37:
                census(p, 4)


if __name__ == "__main__":
    main()
