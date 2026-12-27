"""Small-support obstruction for either eigenspace mod 71. Python 3."""
from fractions import Fraction as Q


def excess(h, s):
    # s = largest class modulo sign, t = rest of support
    t = h - s
    r = Q(s, 2)
    a = max((115-h-r)/2, 57-t-r-(s-1-r)/70)
    v = max(1, a)
    first = s*(56-r+(v-1)**2)
    v = max(Q(3, 2), a)
    second = s*(113-2*r+(v-1)**2-v-Q(t, 2))-Q(t*t, 16)-Q(t*(t-1), 2)
    r0 = Q(min(t, s), 2)
    u = max(1, (115-h-r0)/2)
    return max(first, second)+t*(56-r0+(u-1)**2)-h*(h-58)


def sweep(m):
    cases = [(excess(h, s), h, s) for h in range(58, m+1) for s in range(2, h+1)]
    gap, h, s = min(cases)
    print(len(cases), 'cases through', m, 'least excess', gap, 'at h,s', h, s)
    return gap


if __name__ == '__main__':
    for gap in (1, 3, 5, 15):
        print(gap, gap**2-gap+3, gap**2+gap+3)
    assert 7*1729-8*1520+57 == 0 and 1729+1520+1 == 3250
    assert sweep(91) > 0
    assert sweep(92) <= 0
    assert {a for a in range(71) if (a*a-7*a+1)%71 == 0} == {29,49}
    for a in (29,49):
        assert next(k for k in range(1,71) if pow(a,k,71)==1)==35
    assert [m for m in range(1,57) if 3*m%35==0]==[35]
    for x in range(71):
        for y in range(71):
            if not (x or y):
                continue
            seq = [(x*pow(29,k,71)+y*pow(49,k,71))%71 for k in range(35)]
            assert max(seq.count(v) for v in set(seq)) <= 2
            w = 35-seq.count(0)
            assert w in (34,35)
            assert sum(seq.count(-v%71) for v in seq if v) == (34 if w==34 else 0)
            hits = 162*w-3*w*w+6*(2*w-35)
            assert hits == (2238 if w==34 else 2205)
    print("3 branches: roots 29,49 of order 35, 5040 nonzero waves")
    assert (3*57%71, pow(29,7,71), pow(29,21,71)) == (29,25,5)
    assert 2136 == 2238-3*34 and 38*56 < 2136 <= 39*56
    print("single and double hits: 2238 or 2205, failures >= 2136 across >= 39 branches")
