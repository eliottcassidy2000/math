"""Check the finite certificate for opposing denominator-9/27 subfamilies at every valuation."""
from collections import Counter
from itertools import combinations

CENTERS = {9: 2, 27: 14}
# Width and four raw addresses, with distinguished edges listed consecutively.
DIRECT = {
    9: ((6, (28, 56, 10, 46)), (7, (63, 119, 18, 90)),
        (8, (124, 236, 34, 178)), (9, (234, 458, 66, 354))),
    27: ((7, (48, 68, 45, 89)), (7, (48, 104, 12, 84)),
         (8, (82, 194, 10, 154)), (9, (186, 410, 6, 294))),
}
# Within the common prefix x = center mod 2^k, the winning high code is Q(x/s).
PERIODIC = {
    9: ((7, (58, 114, 16, 88)), (9, (251, 331, 168, 280)),
        (9, (234, 282, 221, 301))),
    27: ((10, (481, 641, 351, 575)), (7, (49, 109, 7, 91)),
         (8, (114, 122, 97, 105))),
}


def iterate(numerator, denominator, steps):
    word = 0
    for j in range(steps):
        if numerator & 1:
            word |= 1 << j
            numerator = (3*numerator + denominator)//2
        else:
            numerator //= 2
    return word, numerator


def valuation(value):
    return (value & -value).bit_length()-1


def interlaced(plane):
    a, b, c, d = plane
    masks = (a^b, a^c, a^d)
    return min(masks) >= max(m & -m for m in masks)


def seed(width, quad, denominator, center):
    a, b, c, d = quad
    assert len(set(quad)) == 4 and a^b^c^d == 0 and max(quad)<2**width
    t = valuation(a^b)
    assert valuation(a^c) < t
    values = [iterate(x-center, denominator, width) for x in quad]
    outs = tuple(w for w,_ in values)
    assert outs[0]^outs[1]^outs[2]^outs[3] == 0
    assert len({(w.bit_count(), num) for w,num in values}) == 1
    assert interlaced(quad) and interlaced(outs)
    return t, (a % (1<<t), c % (1<<t))


def unequal_gates(q, pair, a, b, denominator):
    def image(x):
        return iterate(a*x+b, denominator, q+2)[0]
    def gate(i):
        return (image(i)^image(i+(1<<q))) >> (q+1)
    return gate(pair[0]) != gate(pair[1])


def check():
    for s,z in CENTERS.items():
        other = 27 if s==9 else 9
        other_z = CENTERS[other]
        for t,(r,quad) in enumerate(DIRECT[s],2):
            q, pair = seed(r,quad,s,z)
            assert q == t and r <= t+5
            assert all(3**word.bit_count()==s and numerator==s for word,numerator in
                       (iterate(x-z,s,r) for x in quad))
            assert unequal_gates(t,pair,1,-other_z,other)
        catalog = []
        for r,quad in PERIODIC[s]:
            q,pair = seed(r,quad,s,0)
            assert q <= 5 and r <= q+5
            catalog.append((q,pair))
        masks = [0]*len(catalog)
        for t in range(6,73):
            for j,(q,pair) in enumerate(catalog):
                k = t-q
                if (1<<k) <= z:
                    continue
                w,b = iterate(z-other_z,other,k)
                a = pow(3,w.bit_count(),1<<(q+2))
                if unequal_gates(q,pair,a,b,other):
                    masks[j] |= 1<<(t-6)
        assert masks[0]|masks[1]|masks[2] == (1<<67)-1
        print(s, 'coverage at t=6..72', *(hex(m) for m in masks))


def marginal_witness():
    n = 16
    q = [iterate(x,1,4)[0] for x in range(n)]
    for b in (0,2):
        cells = Counter()
        for a,c,d in combinations(range(n),3):
            e = a^c^d
            if e <= d:
                continue
            quad = (a,c,d,e)
            outs = tuple(q[(x+b)%n] for x in quad)
            if outs[0]^outs[1]^outs[2]^outs[3] == 0:
                cells[interlaced(quad),interlaced(outs)]+=1
        print('native offset', b, [cells[key] for key in
              ((True,True),(False,True),(True,False),(False,False))])


def next_width_witness():
    for width in (4,5):
        n=1<<width
        for offset in (0,4):
            f=[iterate(x+offset,1,width)[0] for x in range(n)]
            errors=Counter((f[x]^f[y]^f[z]^f[x^y^z]).bit_count()
                           for x in range(n) for y in range(n) for z in range(n))
            print('width', width, 'offset', offset, 'zero', errors[0], 'single', errors[1])


if __name__ == '__main__':
    check()
    marginal_witness()
    next_width_witness()
