"""Exact controls for fermat-prescribed-carry-test.md. Python 3.10+."""
from math import gcd


def check(ok, *context):
    if not ok:
        raise AssertionError(context)


def h(x, p):
    x %= p
    check(x, "zero input")
    return (x - 1).bit_count() & 1


def paired(t, k):
    digits = f"{t - 1:0{k}b}"
    return digits[::2] == digits[1::2]


def first_list(a, b, k):
    p = (1 << k) + 1
    check(not h(a, p))
    if h(b, p):
        return "inverse"
    for j in range(2 * k):
        x = a * (1 << j) % p
        y = b * pow(2, -j, p) % p
        r = ((1 << j) + b) % p
        if not r:
            continue
        bit = h(a * r, p) ^ h(r, p)
        check(bit == ((j + (x & -x).bit_length() + (y & -y).bit_length()) & 1))
        if bit:
            return j
    return "pass"


def all_multipliers(k):
    p = (1 << k) + 1
    H = {pow(2, j, p) for j in range(2 * k)}
    counts = [0, 0, 0]
    for A in range(1, p):
        if gcd(A, p) != 1:
            continue
        a = (A << h(A, p)) % p
        b = pow(a, -1, p)
        stage = first_list(a, b, k)
        if stage == "pass":
            check(paired(a, k) and paired(b, k))
            check(f"{a - 1:0{k}b}"[::-1] == f"{b - 1:0{k}b}")
            counts[2] += 1
        else:
            counts[int(stage != "inverse")] += 1
        check((stage == "pass") == (A in H), k, A)
    print(f"k={k} all units (inverse, first shifts, pass) {counts}")


def pair_controls(k):
    # Formal bit reversals, whether or not the two multipliers are inverses.
    p = (1 << k) + 1
    m = k // 2
    H = {pow(2, j, p) for j in range(2 * k)}
    controls = 0
    forward = [pow(2, j, p) for j in range(2 * k)]
    reverse = [pow(2, -j, p) for j in range(2 * k)]
    for word in range(1 << m):
        digits = list(map(int, f"{word:0{m}b}"))
        a = 1 + sum(3 * d * (4 ** (m - j - 1)) for j, d in enumerate(digits))
        b = 1 + sum(3 * d * (4 ** j) for j, d in enumerate(digits))
        c = [1 - digits[0] - digits[-1]]
        c.extend(x - y for x, y in zip(digits, digits[1:]))
        check(b == sum(x * pow(4, j, p) for j, x in enumerate(c)) % p)
        check(a == sum(x * pow(4, -j, p) for j, x in enumerate(c)) % p)
        w = sum(map(abs, c))
        check(w % 2 and (w == 1) == (a in H))
        check(sum(p < 3 * (a * pow(2, j, p) % p) < 2 * p for j in range(k)) == w)
        if w == 1:
            continue
        controls += 1
        # Test the formal first comparisons before imposing ab=1.
        for j in range(2 * k):
            x = a * forward[j] % p
            y = b * reverse[j] % p
            check(h(1 + x, p) ^ h(1 + y, p) == j % 2)
        failures = 0
        for j in range(k):
            x = a * forward[2 * j] % p
            t = b * reverse[2 * j] % p
            check(h(x + 3, p) == 0)
            diff = h(x + 3, p) ^ h(1 + 3 * t, p)
            check(diff == (t > 3 * (p - 1) // 4 and t % 4 == 0))
            failures += diff
        check(failures == w)
        if w < 17:
            check(a * b % p != 1)
    print(f"k={k} nonrotation formal reversals {controls}")


def prescribed(n):
    k = 1 << n
    p = (1 << k) + 1
    J = (1 << (k // 2)) + 1
    L = 1 << (k - n - 2)
    z = pow(3, L, p)
    A = z * pow(J, -1, p) % p
    delta = h(A, p)
    a = (A << delta) % p
    b = pow(a, -1, p)
    stage = first_list(a, b, k)
    check((stage == "pass") == (n in (3, 4)))
    if stage == "pass":
        check(pow(3, (p - 1) // 2, p) == p - 1)
    else:
        r = b if stage == "inverse" else b + (1 << stage)
        u = r * pow(J, -1, p) % p
        check(gcd(u, p) == 1 and h(z * u, p) ^ h(J * u, p) != delta)
    if n <= 9:
        check(all(gcd(r, p) == 1 for j in range(2 * k) if (r := (b + (1 << j)) % p)))
        if stage != "pass":
            product = 1
            for j in range(k):
                for r in (pow(4, j, p) + 3 * b, pow(4, j, p) * b + 3):
                    d = gcd(r, p)
                    check(gcd(product, d) == 1)
                    product *= d
    print(f"F{n} delta={delta} first={stage}")


if __name__ == "__main__":
    for k in (8, 16):
        all_multipliers(k)
    for k in (8, 16, 32):
        pair_controls(k)
    for n in range(3, 13):
        prescribed(n)
