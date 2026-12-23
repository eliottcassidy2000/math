"""Two short reads or one longer read for a two-apex contact word."""

from functools import lru_cache
from itertools import product

from chan_pak_two_apex_23_61 import OUT, STATES, TRANS, covers, transfer


SHORT = ((1, 2), (1, 1, 2))


@lru_cache(None)
def suffix_outputs(index, word, e):
    """Sum the coordinate columns over all placements of the suffix."""
    if not word:
        return OUT[e][index][1:]
    d = word[0]
    if not e:
        d = d // 2 + 2 * (d % 2)
    return tuple(map(sum, zip(*(suffix_outputs(i, word[1:], e)
                                for i in TRANS[d][index]))))


def check_states():
    table = (
        ((32, 16), (42, -6), (18, 18)),
        ((-4, -2), (-18, 0), (66, 6)),
    )
    for e in range(2):
        for i, (_, m, r) in enumerate(STATES):
            a, b, c = suffix_outputs(i, SHORT[0], e)
            d, f, g = suffix_outputs(i, SHORT[1], e)
            pair = (12 * (a-d) + 6 * (b-f) - 19*c + 5*g,
                    6 * (a-d) + 3 * (b-f) + 4*c - 2*g)
            expected = (0, 0)
            if m < 0 and r < 0:
                expected = table[e][0]
            if m < 0 and r == 1:
                expected = table[e][1]
            if m >= 2 and r < 0:
                expected = table[e][2]
            assert pair == expected
            x, y, z = OUT[e][i][1:]
            assert suffix_outputs(i, (0,), e) == (x, 2*y, 3*z)
    print("Both suffix functionals and the zero extension on all 60 states")


def unpack(data, base):
    x, y, z = base
    c = (data + z//2) // z
    rem = data - c*z
    b = (rem + y//2) // y
    a, r = divmod(rem - b*y, x)
    assert not r
    return a, b, c


def recover_two(readings, base):
    a, b, c = unpack(readings[0], base)
    d, f, g = unpack(readings[1], base)
    u, r = divmod(12*(a-d) + 6*(b-f) - 19*c + 5*g - 28, 108)
    v, s = divmod(6*(a-d) + 3*(b-f) + 4*c - 2*g - 14, 18)
    assert not (r or s)
    return u, v


@lru_cache(None)
def long_suffix(n):
    k = 1
    while 3**k < 2**n:
        k += 1
    zeros = (0,)*(k-1)
    return zeros + (2,) + zeros + (1,)


def recover_one(n, reading, base):
    k = len(long_suffix(n)) // 2
    modulus = 3**k
    d = unpack(reading, base)[2] - 2**k
    u = d * pow(2, -2*k, modulus) % modulus
    r, s = divmod(d - 2**(2*k)*u, modulus)
    assert not s
    v = r * pow(2, -k, modulus) % modulus
    return u, v


def host(width, triple):
    t = (width + 2 + 64) // 65
    x, y, z = (a**t for a in triple)
    assert z > 8 * 3**width * (x + y) and y > 8 * 3**width * x
    return x, y, z


def read(word, base):
    triple = transfer(word)[1:]
    value = sum(a * b for a, b in zip(base, triple))
    assert unpack(value, base) == triple
    return value


def check(word, triple):
    n = len(word)
    values = tuple(sum(((d >> b) & 1) << (n-i-1) for i, d in enumerate(word))
                   for b in (1, 0))
    pair = host(n+3, triple)
    assert recover_two([read(word+s, pair) for s in SHORT], pair) == values
    suffix = long_suffix(n)
    one = host(n+len(suffix), triple)
    assert recover_one(n, read(word+suffix, one), one) == values


if __name__ == "__main__":
    check_states()
    triple = covers()
    x, y, z = triple
    assert z > 3**65*y and y > 3**86*x
    assert covers(1) == tuple(7*a for a in triple)
    for n in range(1, 7):
        for w in product(range(4), repeat=n):
            check(w, triple)
    print("Both decoders on all 5460 nonempty words through width six")
    for address in ("30020020030021010201010",
                    "2102100210102103030202012001000002010002102000003010020030301"):
        check(tuple(map(int, address)), triple)
        n = len(address)
        print("Width", n, "one-read probe width", n+len(long_suffix(n)))
        from subprocess import run
        from functools import reduce
        from operator import xor
        word = tuple(map(int,address))
        h,*coord = transfer(word)
        p = sum(a*b for a,b in zip(coord,triple))
        assert p%7==1 and sum(a*b for a,b in zip(coord,covers(1))) == 7*p
        for mask in (1,2):
            occupied = [i for i,a in enumerate(word,1) if mask&a]
            assert reduce(xor,occupied)==n
            assert len(occupied)=={23:6,61:16}[n]
            assert all(b-a>1 for a,b in zip(occupied,occupied[1:]))
        for v in (h,p):
            command = f'p={v}; c=primecert(p); print([isprime(p),primecertisvalid(c)])\n'
            r = run(['gp','-fq','-s','128M'], input=command,text=True,capture_output=True,check=True)
            assert r.stdout.strip()=='[1, 1]'
        print("Bare prime",h,"lower prime",p,"upper",7*p)
