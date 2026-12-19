"""Exact binary phase-ring test for the Fourier orientation theorem."""


def check(m):
    size = 2*m
    mask = (1 << size) - 1

    def shift(x, j):
        j %= size
        return ((x << j) | (x >> (size-j))) & mask

    def star(x):
        return sum((x >> i & 1) << (-i % size) for i in range(size))

    def mul(x, y):
        ans = 0
        while x:
            ans ^= shift(y, (x & -x).bit_length() - 1)
            x &= x-1
        return ans

    pairs = [(y, star(y)) for y in range(1 << size)
             if y ^ shift(y, m) == mask]
    if not (len(pairs) == 1 << m):
        raise AssertionError()
    unitary = passed = 0
    odd = sum(1 << i for i in range(1, size, 2))
    for g in range(1 << size):
        if mul(g, star(g)) != 1:
            continue
        unitary += 1
        count = sum(mul(g, rev) == y for y, rev in pairs)
        good = ((g & odd).bit_count() + m-1) % 2 == 0
        if not (count == (1 << ((m+1)//2) if good else 0)):
            raise AssertionError()
        passed += good
    if not (2*passed == unitary):
        raise AssertionError()
    print(f"m={m}: {unitary} unitary words, {passed} admit fixed toggles, "
          f"{1 << ((m+1)//2)} toggles each")


if __name__ == "__main__":
    for m in (1, 2, 4, 8):
        check(m)
