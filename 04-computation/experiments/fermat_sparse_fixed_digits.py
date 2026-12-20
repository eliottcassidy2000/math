"""Uniform raw Pascal digit selector from n=33. No Fermat factorization input."""

# Omitted positions in the 32-bit block above d+1 low places.
# For d=4 use a 33-bit block with one additional position at the bottom.
SKIP = (
    1719091200, 2468258048, 653723648, 4399767553, 653722624,
    1651705120, 578750720, 645857408, 3056795682, 641663552,
    653721728, 1714618704, 187794068, 1494974848, 1494843924,
    1719074820, 2266726536, 645857312, 3056795657, 288981511,
    252936608, 252936354, 252936608, 578748419, 118980772,
    32735276, 566460536, 421233409, 566460536, 29589625,
    578748425,
)


def check(claim):
    if not claim:
        raise ArithmeticError("invalid selector or bound")


def positions(n):
    """The raw zero-based positions to compare with 1."""
    check(n >= 33)
    ell = 6
    while (1 << (ell+1)) + ell+1 <= 2*n+4:
        ell += 1
    d = n-ell-26
    start = d+1-(d == 4)
    hidden = SKIP[min(d, 31)-1] << start
    return [j for j in range(n-ell+7) if j != 1 and not (hidden >> j & 1)]


def minimum_time(s, width, mask):
    """Invert the affine recurrence on each of the 2^11-1 nonempty submasks."""
    mod = 1 << width
    a = pow(3, 1 << s, mod << (s+2))
    c = (3*((a-1) >> (s+2))) % mod
    jumps = []
    mul, add = a % mod, c
    for j in range(width):
        check(add % (2 << j) == 1 << j)
        jumps.append((mul, add))
        mul, add = mul*mul % mod, (mul+1)*add % mod
    best = mod
    target = mask
    while target:
        value = t = 0
        for j, (mul, add) in enumerate(jumps):
            if (target ^ value) >> j & 1:
                t += 1 << j
                value = (mul*value+add) % mod
        check(value == target)
        # Independent formula for the t-th entry without the jump table.
        check((3*pow(3, t << s, mod << (s+2))-3) % (mod << (s+2))
              == target << (s+2))
        best = min(best, t)
        target = (target-1) & mask
    return best


if __name__ == '__main__':
    for d, mask in enumerate(SKIP, 1):
        s = d-(d == 4)
        width = 32+(d == 4)
        check(mask.bit_count() == 11 and mask < (1 << width))
        earliest = minimum_time(s, width, mask)
        bound = {4: 132000000, 9: 62000000}.get(d, 9 << 23)
        check(earliest > bound)
        print('d, mask, first positive match, bound', d, mask, earliest, bound)
    # Check the two improved integer bounds for n=36 and n=41.
    for n, s, limit in ((36, 3, 132000000), (41, 9, 62000000)):
        k = 1 << n
        R = limit << s
        h = (4*k*R//3).bit_length()-1
        check(h*R > k)
    print('F33 read', *positions(33))
    print('sparse digit tests passed at all 31 block shapes')
