# Two minimal exponent faces under an actual multiplicative cap

Fix positive real weights a,b. For T large, consider nonnegative integer points with a x + b y ≤ T. A finite homomorphic report followed by an arbitrary bit must decide whether x y = 0. The minimum report size, even if one permits arbitrary finite joint images, is

$$
\frac{3T^2}{4ab}+O_{a,b}(T).
$$

One cyclic report of **odd** order attains the same formula. Thus for excess powers of distinct fixed primes p,q under the true multiplicative cap p^x q^y ≤ X, one auxiliary-prime character and one final bit suffice at order (3/(4 log p log q)) (log X)^2 + O(log X). Any bank of finite homomorphic reports needs at least that leading joint image size. This extends the [exact total-exponent cap theorem](https://github.com/eliottcassidy2000/math/blob/a3f2edb9489cb149f575951011619f1f02d034a8/research/gilbreath-two-face-union-sharp-cyclic-hexagon.md) to logarithmic weights; it is not a thin-shell claim.

## Hexagon lower bound

For a displacement d=(u,v), put h(d)=max(|au|,|bv|,|au+bv|). This is also the larger of the weighted masses of its positive and negative parts d+ and d−. If 0<h(d)≤T−a−b, orient d so d+ has a strictly positive coordinate. Add one to each coordinate where d+ is zero, in both endpoints d+ and d−. The first endpoint is interior, and the second still has a zero where d+ was positive. Both are under the cap. Thus the report kernel misses all nonzero integer displacements in that smaller hexagon.

Consequently all integer sites in h≤(T−a−b)/2 have different reports. The unit hexagon in the scaled coordinates (au,bv) has area 3, by removing two half-unit corner triangles from a square of area 4. Comparing each lattice site to its unit square, only O_(a,b)(T) cells meet the boundary. This yields the asserted lower bound.

## Constant-error rounding, preserving oddness and cyclicity

At scale R, start from real basis vectors (R/a,−R/(2b)) and (R/(2a),R/(2b)). A nonzero integer combination (i,j) has norm at least R. Indeed in units of R its three norm readings are |i+j/2|, |(j−i)/2|, |i/2+j|. If all three are less than 1, the two integers 2i+j and i+2j lie between −1 and 1. Solving gives |i|,|j|≤1, and the only nonzero candidates satisfying the first and third readings are ±(1,−1), excluded by the second. Also, writing h0 for this normalized norm, linear inversion gives |i|+|j|≤4h0.

Choose an integer k nearest R/(2a); replace the first coordinates by 2k+1 and k. Round the second coordinates to the nearest even and odd integers respectively. In each vector this changes the weighted norm by at most E=2a+b. Therefore the new combination has norm at least (R−4E)h0. Set R=T+4E+1. A collision between any two cap points has norm at most T, so it cannot arise from this lattice. In fact this construction separates every cap point, more than the decision requires; it uses the exact same leading cost forced by merely separating boundary from interior.

The new determinant is odd (first entry odd, both entries of the other column need not be odd, and the first column's second entry is even while the second column's second entry is odd). The gcd of all four entries is one since gcd(k,2k+1)=1. Thus Smith form gives a cyclic odd quotient. The determinant differs from 3R²/(4ab) by O_(a,b)(R), completing the estimate. For fixed prime weights, prescribe the two cyclic generator values as Kummer character values at an auxiliary prime: at odd order a positive supported rational cannot have its real radical in the cyclotomic field unless that radical is rational, since the field it generates would be real and Galois and the odd-power equation has a unique real root. Kummer theory and Chebotarev then realize the desired row. No bound on the size of that auxiliary prime is part of this argument.

## Finite check on 2 and 3

At X=10,000 there are 67 carrier points, and the minimum **cyclic** order is 80. The row 4x+13y works; to reproduce the minimum, enumerate the points using integer powers, then run:

~~~python
def minimum(cap):
    S = []
    x, p = 0, 1
    while p <= cap:
        y, q = 0, 1
        while p*q <= cap:
            S.append((x, y))
            y, q = y+1, q*3
        x, p = x+1, p*2
    for m in range(1, 81):
        for u in range(m):
            for v in range(m):
                A = {(u*x+v*y) % m for x,y in S if x*y == 0}
                if all((u*x+v*y) % m not in A for x,y in S if x*y):
                    return len(S), m, u, v

assert minimum(10000) == (67, 80, 4, 13)
~~~

This even optimum is actually realizable: at Q=12161, raising 2 and 3 to 152 gives 4533 and 6724. The latter has exact order 80 by the 40th- and 16th-power tests, and its 68th power is 4533. Its 37th power is a generator g with g^4=4533 and g^13=6724. Trial division up to 110 certifies Q.

The carrier is a multiplicatively capped exponent lattice, not actual prime gaps. Like the [integral hexagonal limit example](https://github.com/eliottcassidy2000/math/commit/f4790d0033121676ba35ff210fa6f7af34fede90), determinant and arithmetic realizability are separate; the odd cyclic rounding above meets both without changing the area constant.
