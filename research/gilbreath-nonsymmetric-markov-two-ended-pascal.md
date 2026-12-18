# Exact nonsymmetric Markov cooling from both ends of a dyadic interval

The [near-top syndrome method](https://github.com/eliottcassidy2000/math/blob/6caff06905eebdf25ed173b0cbe9c8f60d2361d0/research/gilbreath-markov-weighted-pascal-fold.md) uses P−D live bits at period P. The [increment method](https://github.com/eliottcassidy2000/math/blob/396a76a544d85e7aff256e0c92a7adf981a044c4/research/gilbreath-additive-markov-cooling-all-folds-linear.md) eliminates all syndrome bits for additive chains. For general (even nonsymmetric) binary Markov weights, a second method is fast at the **bottom** of the same interval.

Let H<D≤2H=P with H a power of two. After grouping the bonds cyclically by residue modulo P, their matrices are K_0,…,K_(P−1); retain the initial weight A(x_0). As usual take D<L so the period extension is unique. The Pascal split writes each surviving period uniquely as (u,u XOR v), with u an arbitrary H-bit word and v in the H-site degree-(D−H) Pascal code. Condition on v, not on either strand.

For 0≤i<H−1, the joint bond along the unmarked strand u becomes
```
L_i(a,b) = K_i(a,b) K_(i+H)(a XOR v_i,b XOR v_(i+1)).
```
For the last bond use
```
L_(H−1)(a,b) = K_(H−1)(a,b XOR v_0) K_(P−1)(a XOR v_(H−1),b).
```
Multiplying L_0,…,L_(H−1) and closing with initial weight A yields the whole weight for this v. In particular the twisted seam is included even when the last physical bond is neutral. Sum over v. Enumeration in Gray order generates each new v in O(H) operations by XORing one Pascal column (a binomial coefficient is odd exactly at the superset indices of the column). Thus the lower-end algorithm is O(L+H·2^(D−H)) operations. Combining it with the upper-end syndrome method gives
```
O(L + P·2^min(D−H,P−D)).
```
There is a linear-time neighborhood on **both** sides of every power of two, and worst exponent P/4 in an interval rather than nearly P/2. D=1 can be obtained directly by summing the two constant tapes. The algorithm is for arbitrary nonnegative bond weights, even zero transitions; normalize by the unconstrained path weight when needed.

Integer replay checked all 55 pairs 3≤L≤12 and 2≤D<L against exhaustive trial of all 2^L tapes, using inhomogeneous matrices including zeros. This is synthetic; no claim that actual prime half-gaps obey a Markov rule.
