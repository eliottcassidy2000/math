"""A second coprime profile for the sevenfold cube-root window."""
from fractions import Fraction
from math import gcd, isqrt

from chan_pak_last_win import P
from chan_pak_remarking_23_and_seven import data

C = ([254,156,248,48,224,66,138,40], [254,148,248,114,224,194,130,8])
C7 = [1022,988,888,944,864,450,648,788,576,32]
# h, L, k with alpha=0
A_PROFILE = (29,91,49)
C_PROFILE = (91,557,315)


def profiles():
    for j, rows in enumerate(C):
        assert data(rows,126) == (91,557,0,315+2*j)
    assert data(C7,1006) == (637,3899,0,2205)
    assert [(i,j) for i in range(8) for j in range(i+1,8)
            if (C[0][i]^C[1][i]) >> j & 1] == [(1,3),(3,6),(5,7)]
    for rows, mask in ((C[0],126),(C[1],126),(C7,1006)):
        reach = ((1 << len(rows))-1) ^ mask
        for _ in rows:
            reach |= sum(1 << j for j, r in enumerate(rows) if r & reach)
        assert reach == (1 << len(rows))-1

    # The five simultaneous readings have the same input, with no division.
    for rows, mask, offset in (
            ([126,84,120,114,96,2,32],122,25),
            ([126,68,120,114,98,2,32],122,27),
            ([1022,948,1016,1010,992,192,898,768,544,32],1018,175),
            ([510,492,504,48,482,448,136,264,72],508,177),
            ([510,444,504,80,480,456,386,264,8],508,191)):
        h = 15 if offset < 100 else 105
        assert data(rows,mask) == (h,3*h,0,offset)


def rev(x,w):
    return int(format(x,'0%db' % w)[::-1],2)


def base(X):
    choices = []
    for profile in (A_PROFILE,C_PROFILE):
        h,t,_ = profile
        j = (X*h//(t*t)).bit_length()-1
        margin = min(X*h-(t*t << j), ((t+h)**2 << j)-X*h)
        if margin > 0:
            choices.append((Fraction(margin,h),j,profile))
    _,j,profile = max(choices)
    h,t,_ = profile
    c,w = 1+(j%2),(j+1)//2
    m = 1 << w
    s = (X.bit_length()-1)//6
    B = 1 << s
    target = isqrt(4*c*X*h-1)+1
    S = ((target-t*m+h*B-1)//(h*B)+1)*B-1
    a = h*(S+1)+t*m
    y = isqrt(a*a-4*c*X*h)
    u = (a+y+c*h)//(2*c*h)
    v = S-c*u
    assert 0 <= v < m and u > 0
    n = u*m + m-1-rev(v,w)
    return profile,n,w,c,s


def height(profile,n):
    h,t,k = profile
    return k+(h+t)*n-h*P(n)


def band(sample, modulus, digits):
    profile,n,w,c,s = sample
    assert 4+digits+2 <= s-c+1
    assert all(not ((n >> (w+d) ^ n >> (w-c-d)) & 1) for d in range(s-c+1))
    result = {}
    for bit in (0,1):
        x = n ^ (bit << w) ^ (bit << (w-c))
        for z in range(1 << digits):
            v = x ^ (z << (w+4)) ^ (rev(z,digits) << (w-c-3-digits))
            p = height(profile,v)
            result[p % modulus] = v
            if 2*len(result) == modulus:
                return result
    return result


def density():
    from collections import Counter
    X,W = 1 << 24, 1 << 22
    hits = Counter()
    for profile,expected in ((A_PROFILE,39993),(C_PROFILE,6983)):
        h,t,k = profile
        row = Counter()
        for n in range((X-k)//(h+t),(X+W-k)//t+1):
            v = height(profile,n)
            if X < v <= X+W:
                row[v] += 1
        assert sum(row.values()) == expected
        hits.update(row)
    assert Counter(hits.values()) == {1:45985,2:491,3:3}
    print(sum(hits.values()),'presentations and',len(hits),'distinct heights')


def main():
    profiles()
    density()
    assert Fraction(91**2,29) < Fraction(557**2,8*91) < Fraction(120**2,29)
    assert Fraction(120**2,29) < Fraction(2*91**2,29) < Fraction(648**2,8*91)
    assert all(gcd(h,t) == 1 for h,t,_ in (A_PROFILE,C_PROFILE))
    samples = {}
    for j in range(768):
        X = (256+j) << 192
        profile,n,w,c,s = base(X)
        assert abs(height(profile,n)-X)**3 < 10**9*X
        samples.setdefault((profile,c),(profile,n,w,c,s))
    assert len(samples) == 4
    for case,sample in samples.items():
        modulus = 4*7*13*29
        hits = band(sample,modulus,18)
        assert len(hits) == modulus//2
        print(case,len(hits),'odd classes modulo',modulus)
    print('All profiles and 768 placements passed')


if __name__ == "__main__":
    main()
