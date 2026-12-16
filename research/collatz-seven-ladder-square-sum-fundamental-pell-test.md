# The 7, 21, 63 ladder has only an upper-even square-sum rail

**Status:** exact square-sum reduction; ten all-height spacing checks; finite tournament consequence. No Collatz descent claim or general tournament attainment claim.

Let a_k=(7·3^k−1)/2 and b_k=(7·3^k+1)/2 for k≥0. This starts (3,4),(10,11),(31,32). The sums 7·3^k all have 7-adic valuation 1, though they alternate between two square classes (7 and 21). The signed affine numerators satisfy a_{k+1}=3a_k+1 and b_{k+1}=3b_k−1. They are not automatically shortcut Collatz iterates: a shortcut divides by 2, and the odd-only accelerated step also needs the exact number of halvings. In fact when k is even, a_k is odd and v₂(3a_k+1)=1. When k is odd, b_k is odd and v₂(3b_k−1)≥2 because 7·3^{k+1}+1≡0 mod 8. This is a ladder of signed numerators, with genuinely asymmetric dyadic marks.

## Only even-index upper endpoints can meet by a square

Lower/lower sums are −1 mod 7. Any mixed sum a_j+b_k has the form (7/2)3^m(1+3^d), with m=min(j,k) and d=|j−k|. If d is odd, 3^d≡3 mod 8, so the sum has 2-adic valuation 1. If d is even, the order of 3 modulo 7 is six and 3^d≠−1 mod 7, so the sum has 7-adic valuation 1. Hence the lower rail is entirely isolated even against upper endpoints arbitrarily far away.

The upper residues b_k modulo 8 repeat 4,3,0,7. Comparing with the square residues {0,1,4} shows both indices of an upper/upper edge must be even. This includes all cross-pair edges, not merely the original within-pair ones.

## Each spacing reduces to one fundamental Pell solution

Take the only possible edge shape b_{2n}, b_{2n+2r} with r≥1. Their sum is 1+D_r·9^n where D_r=7(1+9^r)/2. Since 9 has odd order modulo 7, v₇(D_r)=1 and D_r is nonsquare. Thus adjacency is equivalent to the Pell equation x²−D_r y²=1 with y=3^n. Here D_r≡2 mod 3.

Write x_m+y_m√D=(x_1+y_1√D)^m for the positive Pell solutions, with x_1+y_1√D fundamental and D≡2 mod 3 nonsquare. If y_m is a power of 3, then **m=1**:
1. y_1 divides y_m, so y_1 is a power of 3; since y_m is odd the index m is odd (the y recurrence has even trace and y_0=0).
2. If y_1=1, then 3 divides x_1. Modulo 3 the y recurrence is y_{m+2}=−y_m, hence y_m is a 3-unit at odd indices. So y_m=1 and m=1.
3. Otherwise 3 divides y_1 and x_1 is a 3-unit. Expanding powers gives y_m/y_1 ≡ m x_1^{m−1} mod 3. If 3 does not divide m, this quotient is a 3-unit and for m>1 it is greater than one. If 3 divides m, then y_3 divides y_m and y_3/y_1=(2x_1−1)(2x_1+1). Both factors exceed one and exactly one is divisible by 3. Either way higher m is impossible.

So at each spacing there is at most one edge and it occurs exactly when the fundamental Pell denominator is a power of 3. This test is **uniform in height** at that spacing. Continued fractions for r=1,…,10 give first +1 convergent positions 2,4,8,16,16,148,76,3764,2854,9694 (counting the initial convergent as position one). Removing all powers of 3 from those denominators leaves residues mod 100 of 1,17,13,25,87,27,33,63,49,36. Only the first is a power of 3, with denominator 1. Consequently 4+32=36 is the only square-sum edge at original index spacings ≤20 anywhere on the entire ladder. The classification at spacings r>10 is open here.

### Replay
```python
from math import isqrt
def fundamental(D):
    A = a = isqrt(D)
    P, PP, Q, QQ, m, d, count = 1,0,0,1,0,1,0
    while True:
        P, PP, Q, QQ = a*P+PP, P, a*Q+QQ, Q
        count += 1
        if P*P-D*Q*Q == 1:
            return P,Q,count
        m=d*a-m
        d=(D-m*m)//d
        a=(A+m)//d
def strip3(y):
    while y%3 == 0:
        y//=3
    return y
assert [strip3(fundamental(7*(1+9**r)//2)[1])%100
        for r in range(1,11)] == [1,17,13,25,87,27,33,63,49,36]
assert fundamental(35) == (6,1,2)
```

## Exact Zsigmondy role and the Chan–Pak-style readout

The first multiplier is 7=Φ₆(3), a primitive prime divisor of 3⁶−1; the factors 3 in 21,63 are from row dilation, not newly acquired primitive divisors. For a gap d>1, Bang–Zsigmondy applied to 3^{2d}−1 gives a prime of order 2d dividing 3^d+1 (the d=1 case has only 2, already present at exponent 1). In the mixed-sum test the order-six prime enters only if d≡3 mod 6, but then d is odd and the 2-adic obstruction already rules out a square. Primitive appearance alone is not an assertion of odd valuation.

For a tournament readout, take the ascending transitive order on a finite initial ladder and reverse an arc exactly when its endpoints sum to a square. For every initial bank of three through 21 pairs, there is precisely one reversed arc, 32→4. The straight increasing path remains legal because the reversed endpoints are nonadjacent. Every other Hamiltonian path uses 32→4; the three intervening labels 10,11,31 independently go before 32 or after 4, with forced increasing order in each segment and forced exterior labels. Hence there are exactly 1+2³=9 directed Hamiltonian paths. This concrete attainment uses a square-sum seam and demonstrates what survives the orientation; it is not a general Chan–Pak construction.

The archive’s [Pell square-clock analysis](https://github.com/eliottcassidy2000/math/blob/6843b70f/research/collatz-pell-square-exact-clock-all-prime-powers.md) also uses Pell coordinates for square joins. Here the invariant is not a residue clock or an orbit descent, but the obstruction to an entire fixed-spacing band coming from a pure-power Pell denominator. A useful next test is to classify D_r whose least Pell denominator is a power of 3, or to find the earliest spacing beyond r=10 with such a denominator.
