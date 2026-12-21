# Protecting whole omission orders changes the dyadic defect exponent

This extends [Kaczynski's unprotected partition law](https://github.com/eliottcassidy2000/math/blob/2a244c535b9486f5f9f96b49a5321df4eac7f6d4/research/gilbreath-optimal-order-bank-partition-function-dyadic-regeneration.md) using the [exact whole-order fault-bank factorization](https://github.com/eliottcassidy2000/math/blob/7d6cea3b16e5139311b8988d4a52f0123fb1fb65/research/heraclitus-gilbreath-whole-order-packet-distance.md). In particular, surviving one whole lost order changes the limiting defect tail from exponent one to exponent two.

## Sampler and theorem

Fix packet distance s with 1≤s≤2c, where each omission order may be used in at most c indistinguishable packets. Take all even widths N in [2^R,2^(R+1)) and sample uniformly over pairs (N, optimal distance-s packet multiset at N). Put X_R=(2^(R+1)−2−N)/2, the number of units of even-width deficit. Then X_R converges in total variation to a probability law X. Define γ=prod_(a≥1)(1−2^(−a)), the binary matrix invertibility constant. Its exact dyadic tail is
```
P(2^q ≤ X < 2^(q+1))  ~  s! γ^s / 2^(s(q+1)),
P(X ≥ 2^q)          ~  [s! γ^s/(2^s−1)] / 2^(sq).
```
Condition on the indicated shell: the remaining deficit X−2^q converges in total variation back to X. For positive real p the p-th moment is finite exactly when p<s. For one erasure without repeats (s=2,c=1), the first moment is therefore finite, the second infinite, and the dyadic tail constant is 2γ²/3≈0.05559904.

## Exact product and regeneration

Let F(i)=[z^s](1+z+...+z^c)^i, a polynomial of degree s in i, with leading coefficient 1/s!. Indeed configurations using s distinct orders give binom(i,s), and configurations using fewer orders contribute terms of lower degree. Since s≤2c, F(i)>0 for i≥2. Put f(0)=F(2) for the special first band and f(i)=F(i) for positive even i.

In the all-bits-set width the factor at bit j≥1 is f(2^j−2). Define a_j=1/f(2^j−2). For fixed x the normalized factor w_j(x) at bit j is
```
a_j                                            if bit j−1 of x is set;
f(2^j−2−2(x mod 2^(j−1)))/f(2^j−2)            otherwise.
```
This subtracts x from an all-ones word without borrowing. A missing bit removes its factor completely; a present bit uses the actual lower residue, with f(0) exactly supplying the first-band adjustment. Thus the finite normalized weight at even width x<2^(R−1) is W_R(x)=prod_(j≤R) w_j(x). In the infinite product W(x) every fixed tail converges positively, since 1−w_j(x)=O_s(x 2^(−j)) for large j. Also W_R(x),W(x)≤L(x)=prod_(j: bit j−1 of x set) a_j, because present-bit factors are ≤1. The dominating sum is prod_j(1+a_j)<∞. It follows that Z_R=Σ W_R(x)→Z=Σ W(x) and the normalized probability laws converge in total variation.

For x=2^q+y, 0≤y<2^q, separate the factor a_(q+1) of its largest missing bit. For fixed y the lower factors converge to W(y). At bit j=q+1+b, b≥1, the ratio of the lower residues tends to 1−2^(−b), so the ratio of the corresponding polynomials tends to (1−2^(−b))^s. The whole infinite upper product tends to γ^s: the tail deficit is bounded by O_s(2^(−b)) uniformly for large q, using the polynomial's leading term (or counting insertions of newly allowed choices). And W(2^q+y)/a_(q+1)≤L(y), summable independently of q. Therefore the ratio converges in l1 to γ^sW(y). With a_(q+1)~s!2^(−s(q+1)), this proves the shell and conditional statements, and summing the geometrically decaying shells gives the displayed tail. Each shell carries comparable x, giving the moment threshold.

## Finite correction when s≥2

For fixed x, the omitted tail T_R=W(x)/W_R(x) satisfies
```
2^R (1−T_R(x)) → 2s x.
```
Expand each polynomial ratio with step 2x and sum 2^(−j) for j>R. Uniformly for x<2^(R−1) the left side is bounded by C_s x: compare F(i−2x) with F(i) by counting bounded multisets containing at least one of the 2x deleted orders, and sum over j>R. Thus the difference's scaled contribution 2^R(W_R−W) is dominated by C_s x L(x). This is summable for s≥2 since Σ_j 2^(j−1)a_j converges. The omitted region x≥2^(R−1) has total weight O(2^(−sR)), by the same missing-bit majorant (or the shell theorem). Hence
```
Z_R−Z = 2s · Z E[X] · 2^(−R) + o(2^(−R)).
```
The ordinary logarithmic finite correction is no longer needed once distance is at least two. For c=1,s=2, direct product summation gives Z_R≈1.254947 and E[X_R]≈0.255178 at R=15. These are finite sums, not claims of exact limiting decimals.

All these laws weight widths by parity-bank count. They do not assert a prime distribution or an integer Gilbreath bound.
