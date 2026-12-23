"""Finite checks for the adaptive terminal bound and the two divisibility examples."""
from itertools import product

from chan_pak_remarking_23_and_seven import ending
from chan_pak_1021_transport import direct
from chan_pak_two_apex_prefix_transport import ext, init, total


def masks(word):
    n = len(word)
    x = [(1 << n) - (2 << i) + (1 - v//2)*(1 << n)
         for i, v in enumerate(word)]
    x.append(sum((v//2) << i for i, v in enumerate(word)))
    return x, sum((v & 1) << i for i, v in enumerate(word))


def left(rows, mask):
    n = len(rows)
    full = (1 << n) - 1
    ends = ending(rows)
    starts = ending([full ^ (1 << i) ^ r for i, r in enumerate(rows)])
    counts = [sum(row) for row in ends]
    counts[0] = 1
    def tagged(row):
        return sum(v for i, v in enumerate(row) if (mask >> i) & 1)
    e = tagged(ends[-1])
    c = sum(tagged(starts[s])*counts[s ^ full] for s in range(1, full + 1))
    return counts[-1], direct(rows, mask, 0, 0), c, e


def probes(word):
    """Check the adjacent-apex formula and the linear coefficients at interior sites."""
    n = len(word)
    u = [v//2 for v in word]
    values = []
    for tag in (0, 1):
        x, b = masks(word)
        b |= tag << n
        h, k, c, e = left(x, b)
        expected = 0
        for i in range(n-1):
            h1 = u[i] + sum(u[j] << (i-j-1) for j in range(i))
            expected += h1*((b >> i) & 1)
        assert e == expected + tag
        vals = init()
        for digit in word:
            vals = ext(vals, digit)
        if tag:
            vals = vals[12:] + vals[:12]
        assert k == total(vals)
        values.append((k,c))
    delta = sum(a-b for a,b in zip(u,[v%2 for v in word]))
    d = -delta + (word[-1]%2-u[-1])
    for i in range(n-1):
        d += word[i]%2*u[i+1] - u[i]*(word[i+1]%2)
        for j in range(i+1,n):
            d += (1 << (j-i-1))*((word[i]%2)*(1-u[j])-u[i]*(1-word[j]%2))
    assert values[0][0]-values[1][0] == d
    addr = sum(bit << (n-j-1) for j,bit in enumerate(u))
    assert values[1][1]-values[0][1] == 1 + addr


def main():
    for w,tag,expected in [
            ('33030030303',0,(573,19365,68985,573)),
            ('33030030303',1,(573,19365,70671,573)),
            ('33300300',0,(195,4263,5598,36))]:
        word = tuple(map(int,w))
        a,b = masks(word)
        data = left(a, b | (tag << len(word)))
        assert data == expected and all(t%3 == 0 for t in data)
        print(w,tag,data)
    for n in range(4):
        for word in product(range(4),repeat=n):
            probes((3,3)+word+(0,0))
    print('85 guarded words checked in both directions')


if __name__ == '__main__':
    main()
