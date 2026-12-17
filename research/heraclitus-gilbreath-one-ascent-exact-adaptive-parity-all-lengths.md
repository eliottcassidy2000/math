# Exact parity cost of allowing one ascent at any marked-edge length

The [dyadic marked-edge lower bound](https://github.com/eliottcassidy2000/math/blob/646de6cffa1efb3b6191d9b80cc608b85eb7618b/research/gilbreath-dyadic-edge-ascent-parity-read-lower-bound.md) shows that all free XOR bits are necessary for every nonconstant budget at dyadic lengths. With arbitrary length L≥4, the exact adaptive XOR cost for **at most one ascent**, conditioned on equal known endpoint bits, is
```
L−1   if L≡0 or 1 (mod 4),
L−2   if L≡2 or 3 (mod 4).
```
Thus some nondyadic lengths save one read, but none save two for this budget. At length 6 the accepting set has 16 points: its size is divisible by 16, yet the exact cost is four of the five free bits. The algebraic obstruction is stronger than the leaf-cardinality test there.

## Symmetric Boolean reduction

As in the dyadic result, the consecutive toggle bits of the marked edge form a full even-weight subspace, through an invertible triangular change from the source bits with endpoints fixed. Eliminate the last toggle. If the remaining d=L−1 toggles form x, their total completed weight is |x|+(|x| mod 2). Hence at most r ascents, for any r, is exactly the ordinary symmetric predicate |x|≤2r on all of F₂^d. All linear queries transport across this identification, up to known constants.

Let M_t denote the parity of the number of accepted x that have every coordinate in a specified t-element set equal to one. For t≤2 and d−t≥1, Pascal cancellation gives `M_t=binom(d−t−1, 2r−t) mod 2`, with the out-of-range binomial convention zero. These are explicit top-degree diagnostics for any r, not just dyadic L. For r=1, M_0 is the parity of 1+d+binom(d,2), M_1=d mod 2 and M_2=1.

## Lower and upper bounds

* If M_0=1, the accepting leaves cannot all have even size. Some accepting leaf is a singleton; d queries are necessary.
* If M_0=0, adaptive depth at most d−1 follows from the [even-set split](https://github.com/eliottcassidy2000/math/blob/65342a232ddf4e17d5c8f748a882fbb45ba98e75/research/gilbreath-parity-saving-two-radical-obstruction.md): while the ambient dimension is at least two, choose a nonzero mask orthogonal to the XOR of the accepted inputs. Both branches have even accepting cardinality, so continue until dimension one, where the answer is constant.
* In the even case with d≡1 mod 4, M_1=1. For a coordinate i the slice x_i=1 has odd accepting count. If all accepting leaves had dimension at least two, their intersections with the slice would be empty or of even size. Depth at most d−2 is impossible.
* In the even case with d≡2 mod 4, M_1=0 and the second-moment matrix Q has diagonal 0 and all off-diagonal entries 1. It is nonsingular because Q=I+J and d is even. If the first query has nonzero mask a, select b with a^T Q b=1. The parity moment of b on either first-query answer is a^T Q b, by the affine branch indicator and vanishing first moments. The same singleton-slice reasoning within that branch requires at least d−2 additional queries. This is the nonsingular case of the radical criterion, specialized to the actual symmetric edge predicate.

For general r the same diagnostics give cost d when M_0 is odd and d−1 when M_0 is even and either M_1 is odd or d is even and M_2 is odd. They need not decide the remaining cases. For example at L=12 and r=2 the accepting count is 562; the leaf-size lower bound and even-set splitting alone give d−1 (a count divisible by two but not four). For any nontrivial budget on length L, one can also embed the full dyadic hardness: use a block of length M, the greatest power of two not exceeding L, with equal endpoint bits, and pad with a fixed closed trace contributing c ascents. Choose c between 0 and floor((L−M)/2) so that 0≤r−c<M/2. This gives a lower bound M−1 even outside the moment cases. It is a lower bound for a single prescribed binary edge, not the actual prime tape or an optimally chosen interior path.

Exact replay enumerated the free-toggle inputs for every L=4,…,16 and checked M_0,M_1,M_2. For example L=4,5,6,7,8 give exact costs 3,4,4,5,7.
