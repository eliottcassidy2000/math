# Exact repunit wrap: presentation costs 3n+2, detection costs 2n+8

For odd n>=3 let N=(3^n-1)/2. In the two-rail named generators of [Lagrange’s repunit wrap](https://github.com/eliottcassidy2000/math/blob/d3aba1cd6cf8aeb7c9b8ab038fc745e856fa7feb/research/lagrange-two-rail-unbounded-detection-presentation-gap.md), the shortest presentation budget is exactly **3n+2**. For odd n>=7, the exact detection budget is **2n+8**, for a gap of n−6. Primality is not needed.

## The top carry removes the logarithmic slack

As in Lagrange, a presentation must contain an odd-multiple read, since otherwise all its relators still hold modulo 2N. Normalize Laurent exponents and write P=(X−2)Q with Q(3)=lN, l=2a+1 positive after a sign. Write r=deg Q, k=||P||_1 and L=2(r+1)+k. Lagrange’s cyclic signed-digit bound gives ||Q||_1>=n and the coefficient comparison gives k>=||Q||_1+2|q_r|. So r>=n is impossible at L<=3n+2. Put s=n−r>=1.

At this budget ||Q||_1<=L<N, hence lN<=||Q||_1·3^r<N·3^r. In particular a<=N_r:=(3^r−1)/2. Normalize the coefficients below r to balanced ternary, leaving the top unrestricted. Replacing an integer digit v by the congruent δ∈{−1,0,1} and passing (v−δ)/3 to the next position never increases mass. The balanced remainder below r is exactly N_r−a, because
```
lN = ((l·3^s−1)/2)·3^r + N_r−a.
```
Thus the normalized top digit is (l·3^s−1)/2. Taking b=ceil(log_3 l)≤r, one has 0≤a≤N_b, so the digits of N_r−a in places b through r−1 are all +1, with no borrow out of the low block. Consequently
```
||Q||_1 >= r−b+(l·3^s−1)/2;
L >= 3n+4−3s−b+(l·3^s−1)/2.
```
At l=1 the correction after 3n is 2 for s=1,2, and at least 8 thereafter. If l>1 the correction is strictly larger, since a·3^s>ceil(log_3(2a+1)) (use 2a+1≤3^a). This gives the lower bound. The all-ones Q=1+X+...+X^(n−1) reads N itself and costs 3n+2, so its single relation presents the wrap relative to the original infinite relations.

In fact it is the **unique shortest odd-multiple polynomial** up to sign and Laurent shift. Equality forces l=1, |q_r|=1, no mass loss during normalization, and s=1 or 2. For s=2 the normalized top is 4, requiring a carry of at least 3 into it; with lower remainder +1 this strictly reduces mass. For s=1 the normalized top is 1; an initial top −1 would likewise require a positive carry that strictly reduces mass. The top therefore starts at 1 with no incoming carry. Work backwards through the +1 digits. A positive carry with remainder +1 strictly reduces mass at its source, and a negative carry cannot be absorbed into a digit whose updated value is +1 without strictly reducing mass by cancellation. Hence all coefficients were already +1.

## Detection

[Hadamard’s exact envelope](https://github.com/eliottcassidy2000/math/blob/0ca727dd00c8e56232ab866579401fe33798f311/research/hadamard-affine-word-radius-exact-integer-envelope.md) at budget 2n+7 is 4·3^(n−2)+1<N for n>=7. At 2n+8, Q=X^n−1 reads 2N. It detects the wrap but does not present it.

The [Zeckendorf staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-staircase-zeckendorf-packing-and-twin-sandwich-mark.md), [persistent Jordan digit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/automorphism-tower-jordan-clock-survives-every-canonical-map.md), and [weighted Ferrers wrap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-ferrers-weighted-wrap-log-phase-survives.md) supply three comparisons: the missing information is the named top carry, not another global magnitude bound. This is for the given marked affine family, not a finite-table halting compiler.
