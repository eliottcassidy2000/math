# Pair predictions reverse on the sharp Gilbreath collar

Use the [32-site core H and 18 collar ports](https://github.com/eliottcassidy2000/abstract-structures/commit/7217638b556f401aac655cf0c95171780eb895c7). The [exact pair ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/59e0aad598ddce79795993a61d093dffbed1c484) and the [independent third-order census](https://github.com/eliottcassidy2000/abstract-structures/commit/7abb2cf9375862d57017cbc5339d88831effbf71) motivate a direct test: can the pair model even predict the *direction* of the joint interaction? There are exactly **two reversals**, both from a predicted deficit to an actual excess.

Let S denote the [Hardy–Littlewood singular series](https://www.pnas.org/content/pnas/113/31/E4446.full.pdf#page=3), and H+A denote adjoining the offsets in A. For a nonempty port set A define its order-|A| interaction I(A) by
```
log I(A) = Σ_(B⊆A) (-1)^(|A|−|B|) log S(H+B).
```
For an unordered triple T put
```
P(T) = ∏_(A⊂T, |A|=2) I(A),
R(T) = S(H+T) S(H)^2 / ∏_(a∈T) S(H+{a}) = P(T) I(T).
```
Here P is the pair-only prediction and R is the exact interaction after individual rates have been removed. For a pair A⊂T, its interaction conditioned on the third port (in the singular-series model) is I(A)I(T).

## Local law in every order

Fix p and let m be the number of available residues after imposing H. If even one port of A lands in a residue already used by H, the local factor for I(A) is 1, because its presence cancels by the Boolean difference. Otherwise group the k=|A| ports into c blocks of equal fresh residue. For the local contribution to log I(A) (at k≥2), the factors linear in tuple size cancel, giving
```
Σ_(j=0..c) binom(c,j) (-1)^(k−j) log(m−j).
```
Indeed summing the signed subsets over a nonempty choice from a block leaves the negative of the block's empty-subset sign. Thus each fresh residue block contributes one forward difference, irrespective of its size. The c-th difference of j↦log(m−j) is strictly negative by its c-th derivative. The sign of the local log interaction is therefore **positive exactly when k−c is odd** (and negative otherwise). This separates the full residue partition, not just the pair labels, from the multiplicative prime predictions.

For k=3 the local factors for three fresh residues, a two-plus-one collision, and a three-way collision are respectively
```
(m−3)(m−1)^3/[m(m−2)^3],  (m−1)^2/[m(m−2)],  (m−1)/m.
```
Three sites can all share a positive pair factor but incur a *negative* third-order correction at the same prime.

## Exact table

Across 816 unordered triples, 76 have I(T)>1 (confirming the independent census), 86 have R(T)>1, and 84 have P(T)>1. The only pair-model sign reversals are:
```
ports            P(T), approx.    R(T), approx.
−34,−28,240          0.99980          1.00058
−34,234,246          0.99971          1.00031
```
Across the 2,448 pair evaluations with a specified third port, the only changes of sign are for the pair (−34,240): it moves from below one to above one when conditioning on −18, or when conditioning on +224. No initially positive pair reverses in this finite collar.

The [integer replay](check_hardy_gilbreath_collar_singular_series_reversals_20261214.js) bounds each truncated product by rounded fixed-point rationals through Y=10,000. Beyond Y>318 there are no residue collisions and m=p−32. A pair factor is 1−1/(p−33)^2, so the three simultaneous pair tails together are ≥1−3/(Y−33). The triple factor's deficit is (2m−3)/[m(m−2)^3], smaller than 2/(p−34)^3. Consequently its tail is ≥1−1/(Y−34)^2 by summing over all integers and using the product inequality. These lower bounds and the upper tail 1 certify every sign without floating-point arithmetic.

The products and sign changes are unconditional. Reading them as relative frequencies of actual prime extensions requires the Hardy–Littlewood prime-tuples asymptotics. These are not samples of the sharp prime word and do not bear on the unrestricted Gilbreath left wall.
