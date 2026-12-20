"""Exact controls for fermat-carry-short-windows.md, Python 3.10+."""


def check(ok, *where):
    if not ok:
        raise AssertionError(where)


def width(k):
    t = 0
    while 2 * 3**t < k + 1:
        t += 1
    return t


def centered(x, p):
    return (x + p // 2) % p - p // 2


def update(x, p):
    return (p < 3 * (x % p) < 2 * p) ^ (p < 3 * (2 * x % p) < 2 * p)


def carry_bit(x, p):
    # Position -1 compares the leading bit with the complemented last bit.
    y = x % p - 1
    return 1 ^ (y & 1) ^ (y >> ((p - 1).bit_length() - 2))


def quiet(x, p, length):
    return not any(update(x * 3**j, p) for j in range(length))


def check_window(k):
    p = (1 << k) + 1
    w = width(k)
    for x in range(1, p):
        check(update(x, p) == (carry_bit(x, p) ^ carry_bit(3 * x, p)), k, x)
        check(quiet(x, p, w) == (2 * 3**w * abs(centered(x, p)) < p))
    forever = []
    longest = 0
    for u in range(1, p):
        j, x = 0, 1
        while quiet(x, p, w):
            x = u * x % p
            j += 1
            if x == 1:
                forever.append(u)
                check(j < 2 * k)
                break
        else:
            longest = max(longest, j)
    check(1 in forever and ((1 << (k // 2)) in forever) == (k == 16))
    print(f"k={k} permanently quiet multipliers {len(forever)}, longest finite prefix {longest}")


def pigeonhole(k, u):
    p = (1 << k) + 1
    seen = {}
    for code in range(3 << (k - 1)):
        mask, c = divmod(code, 3)
        coeff = [c] + [(mask >> j) & 1 for j in range(k - 1)]
        v = sum(a * pow(u, i, p) for i, a in enumerate(coeff)) % p
        if v in seen:
            diff = [a - b for a, b in zip(coeff, seen[v])]
            check(0 < sum(map(abs, diff)) <= k + 1)
            while diff[-1] == 0:
                diff.pop()
            while diff[0] == 0:
                diff.pop(0)
            check(1 < len(diff) <= k)
            check(sum(a * pow(u, i, p) for i, a in enumerate(diff)) % p == 0)
            return diff
        seen[v] = coeff
    raise AssertionError("pigeonhole")


def controls():
    k, p = 16, 65537
    # A non-cyclotomic lift can remain quiet for a finite prefix.
    check(all(quiet(2**j, p, width(k)) for j in range(12)))
    check(not quiet(2**12, p, width(k)))
    # True bounded recurrences, including a wrong orientation of order four.
    for u in (1, p - 1, 256, p - 256):
        coeff = pigeonhole(k, u)
        r = [centered(pow(u, j, p), p) for j in range(50)]
        check(all(quiet(x, p, width(k)) for x in r))
        for j in range(len(r) - len(coeff) + 1):
            check(sum(a * r[j + i] for i, a in enumerate(coeff)) == 0)
    check(width(1 << 33) == 21)


def actual(n):
    k = 1 << n
    p = (1 << k) + 1
    L = (1 << k) // (4 * k)
    m = 2 * k
    a = -((pow(3, k // 2, m * m) - 1) // m) % m
    check(a % 2)
    power = pow(3, 2 * L, p)
    u = pow(2, -a, p) * power % p
    length = width(k)
    first = None
    raw, scaled = 1, 1
    for j in range(64):
        rot = pow(2, (-a * j) % k, p)
        for t in range(length):
            x = raw * rot * 3**t % p
            bit = carry_bit(3 * x, p) ^ carry_bit(x, p)
            check(bit == update(scaled * 3**t, p))
            if bit and first is None:
                first = j, t
        raw = raw * power % p
        scaled = scaled * u % p
    check((first is None) == (n == 4))
    if n == 4:
        check(u == 1)
    # Check the odd blocks and the normalized orientation, allowing sign.
    shift = 3*k//4 + (a-1)//2
    z = pow(3, L, p)
    w = z * pow(2, -shift, p) % p
    if n == 4:
        check(abs(centered(w, p)) == 1+(1 << (k//2)))
    for stride in (1, 3, 5):
        seen = False
        for j in range(0, 64*stride, stride):
            x = pow(z, 2*j+1, p) * pow(2, (-a*j-shift) % k, p) % p
            y = w * pow(u, j, p) % p
            check(x == y or x+y == p)
            for _ in range(length):
                bit = carry_bit(x, p) ^ carry_bit(3*x, p)
                check(bit == update(y, p))
                seen |= bit
                x, y = 3*x % p, 3*y % p
        check(bool(seen) == (n != 4))
    print(f"F{n} length={length} first update {first}")


if __name__ == "__main__":
    controls()
    for k in (8, 16):
        check_window(k)
    for n in range(4, 13):
        actual(n)
