# Three Gilbreath wall patches: a joint Frobenius cancellation invisible to pairs

This extends the [three-divisor wall-patch model](https://github.com/eliottcassidy2000/math/blob/2e1d8e7b8146684f8f39be5796f8ce372770dcb6/research/gilbreath-arithmetic-tensor-wall-patch-rank-and-divisor-gluing.md). The setting is an independent next-bit comparison-gate lift over a supplied lower residue chart. It is not an assertion that these gates all occur independently on consecutive primes.

Write S=Y−X and V_d for the homogeneous binary forms of degree d. Take q a power of 2, 1≤c≤q and q≤d≤q+c−1. There are three rectangular patches with normalized sections
```
X^q V_(d−q),   Y^q V_(d−q),   S^c V_(d−c).
```
Every two spans meet only at zero (the corresponding coprime products have degree >d). Yet **their joint sum has exactly d−q+1 relations**, all of the form (F,F,S^(q−c)F) on the three coefficient spaces. The joint rank is 2d−q−c+2.

Indeed, Y^q=X^q+S^q over F2, so the generated ideal is just (X^q,S^c) in the independent coordinates X,S. Its quotient in degree d has the monomial basis X^i S^j with i<q, j<c and i+j=d. Its dimension is q+c−1−d. Comparing the rank to the three input dimensions proves completeness of the stated relations.

## Actual wall coordinates, not three abstract spaces alone

Use gate row r and column i as in the source, I=q and common homogeneous degree D=q+1+d. The required rectangles are three strips:
```
X strip: i=q,     q+1 ≤ r ≤ 1+d
Y strip: i=q,       1 ≤ r ≤ 1+d−q
S strip: i=q−c,   1+c ≤ r ≤ 1+d
```
The last endpoint 1+d is D−I. Their fixed three-point divisors are (respectively) X^(q+1) times X^q, Y^q and S^c. Thus the formal wall transfer realizes the three-space example literally. At q=c=d=8 the sites are (9,8), (1,8), (9,0); the three full impulse traces sum to zero although every pair is independent. This is a joint wall dependence, not a statement about any one output cell. Horizon at least D suffices.

## The first integral lift has exactly one extra bit per relation

Use the signed integer polynomial version of these columns, with c=q and d=q+t, 0≤t<q/2. After dividing the common X factor and eliminating X^q V_t and Y^q V_t (primitive, disjoint monomial blocks), the last block has rows indexed by X exponent i=t+1,…,q−1 and columns by j=0,…,t. Its entries up to sign are binom(q,i−j). All are even. Divide this last block by 2. Mod 2 its j-th column is a unit at exactly i=q/2+j: for 0<k<q, v2(binomial(q,k))=log2(q)−v2(k), since binomial(q−1,k−1) is odd. The pivot rows are within the surviving range by t<q/2. Hence the remaining t+1 Smith factors over the 2-adic integers are all 2; none is 4. The whole map has 2(t+1) unit factors and t+1 factors 2, and is injective over the rationals. Exactly one additional bit, after subtracting the two pure blocks and dividing by 2, detects each lost direction. This is a polynomial lift; it is **not** a claim that the nonlinear absolute-difference sign prediction itself lifts this way.

For the two-anchor wheel work, the lesson is what to test after obtaining a genuinely admissible set of uncertainties: reduce the wheel-admissible differences against the **joint** wall kernel, rather than asking if every two subsets are independent. The [million-gap finite wheel 2203 certificate](https://github.com/eliottcassidy2000/math/blob/d1922aea7c79f3ac3e52aefb3d28845735d5e0c9/research/gilbreath-two-anchor-wheel-2203-all-completions-by216.md) proves coalescence with supplied data by another method. No smaller wheel bound, actual-prime occurrence of these formal strips, or infinite renewal is asserted.

Replay for the integral claim: build the clipped column matrix for q=2,4,…,128 and t from 0 to q/2−1, divide exactly by 2, reduce modulo 2 and eliminate. All 127 cases have rank t+1; the pivot proof covers all powers.
