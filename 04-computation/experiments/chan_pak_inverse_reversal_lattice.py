"""Inverse height strips with both binary residues, all search bounds integral."""
from collections import Counter
from math import isqrt


def carry(n):
    ans = 0
    while n:
        n, b = divmod(n, 2)
        if b:
            ans += n+(n&1)
    return ans


def rev(n, w):
    return int(format(n % (1 << w), f'0{w}b')[::-1], 2)


def inverse(row, X, W):
    """Exact answers from a dyadic lattice superset. X, W are integers."""
    h, t, e, c = row
    A = h+t
    q = ((X-1).bit_length()+1)//2
    Q = 1 << q
    d = (q+4)//5
    B = 1 << d
    assert B**5 >= Q and Q >= B >= 2
    lim = (X+W-c)//t
    if lim < 1:
        return []
    # |nR(n)-P(n)| <= 2 bitlength(n). Clipping both fractions
    # to d bits changes the scaled product by <= B(AQ+h lim/Q).
    err = 2*h*lim.bit_length()*B**2+B*(A*Q+h*((lim+Q-1)//Q))
    lo, hi = (X-c)*B**2-err, (X+W-c)*B**2+err
    ans = []
    for r in range(e*(Q//2), (e+1)*(Q//2)):
        s, b = rev(r,q), rev(r,d)
        # x' = a+b/B. y' = r+rev(a,d)/B. First bound x'
        # without using the coupled residue, then restore both.
        amin = max(0, (lo//((A*Q-h*r)*B)-b)//B)
        amax = min(lim//Q, (hi//((A*Q-h*(r+1))*B)-b)//B)
        for a in range(amin, amax+1):
            n = a*Q+s
            if not 0 < n <= lim:
                continue
            assert n%2 == e
            approx = (B*a+b)*((A*Q-h*r)*B-h*rev(a,d))
            F = c+A*n-h*carry(n)
            assert abs((F-c)*B**2-approx) <= err
            if lo <= approx <= hi and X < F <= X+W:
                ans.append((n,F))
    return sorted(ans)


def forward(row, X, W):
    h, t, e, c = row
    return [(n,F) for n in range(2-e,(X+W-c)//t+1,2)
            if X < (F := c+(h+t)*n-h*carry(n)) <= X+W]


def main():
    for exponent in (18,22,24):
        X = 1<<exponent
        for h,t,c in [(29,91,49),(91,557,315)]:
            for e in (0,1):
                row = h,t,e,c
                for W in (isqrt(X)//2, X//4):
                    answers = inverse(row,X,W)
                    assert answers == forward(row,X,W)
                    counts = Counter(F for n,F in answers)
                    assert all(F%2==1 for F in counts)
                    if counts:
                        height, amount = counts.most_common(1)[0]
                        assert len(inverse(row,height-1,1)) == amount
                    print('X, W, h, e, addresses, heights, max fiber', X,W,h,e,
                          len(answers),len(counts),max(counts.values(),default=0))


if __name__ == '__main__':
    main()
