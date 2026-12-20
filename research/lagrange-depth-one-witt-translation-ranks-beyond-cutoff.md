# Depth-one translation ranks: dependent directions and higher degree cutoffs

The [depth-one specialization](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ad09771ad85d56c94f7f4e41248beab9b8236dad/research/heraclitus-depth-one-witt-translation-exact-rank.md) of Project 11 uses total-degree truncation and independent prime-field translation directions. Two distinctions are useful for interpreting that check: independence is unnecessary below the first characteristic cutoff, and above it the depth-one polynomial model has a replacement formula rather than the original binomial. Neither claim pertains to higher Witt coordinates. The [observation gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) likewise separates a marked Newton basis from the information recovered after passing to a different coefficient model.

Let V_L be polynomials of total degree strictly less than the positive integer L in m variables over F_p. Write Δ_v f(X)=f(X+v)−f(X).

## Dependent directions below p

For L≤p, any list of **nonzero** v_i, independent or not, and nonnegative orders a_i with a=Σa_i, gives
```
rank_VL ∏ Δ_(v_i)^(a_i) = binom(m+L−1−a,m)   for a<L,
                         0                   for a≥L.
```
Each difference lowers total degree by at least one, with graded map directional differentiation. On homogeneous degree d<L, pair the monomial basis with formal dual monomials by diagonal factorials e!, all units because |e|<p. Under this pairing the transpose of ∂_v is multiplication by a nonzero linear form L_v on the ordinary homogeneous dual polynomial ring. The product of these linear forms to their indicated powers is nonzero and multiplication is injective, including when the forms repeat or are dependent. Hence the graded degree-d to degree-(d−a) map is onto for every a≤d<L. Starting with the highest remaining degree of a target of total degree <L−a and correcting successively proves surjectivity onto V_(L−a), with no simultaneous coordinate alignment.

## Exact all-cutoff formula for independent directions

For independent directions, change coordinates so that they become unit translations. Write a_i=0 for unmarked directions. Put Z_i=X_i^p−X_i, invariant under F_p translations. For any positive cutoff L a basis of V_L is
```
 ∏ Z_i^(b_i) binom(X_i,e_i),     b_i≥0, 0≤e_i<p,   p|b|+|e|<L.
```
Indeed each vector is a nonzero multiple of X^(pb+e) plus lower-degree monomials; quotient and remainder at p give every monomial label exactly once. The coordinate difference keeps b_i fixed and moves e_i down one, or kills an e_i=0 vector. This is the same Pascal edge within each block, but the invariant power b_i does not participate in it.

The rank is consequently the number of such labels with e_i≥a_i for every i. If some a_i≥p it is zero. Otherwise a compact formula for any L is
```
rank = [z^(L−1)] (1/(1−z)) (1/(1−z^p)^m)
                   × ∏_(i=1)^m z^(a_i)(1−z^(p−a_i))/(1−z).
```
All surviving basis images are independent because their shifted b,e labels are distinct. For L≤p the b=0 block contains all degrees that can be used, proving consistency with the original formula.

For one nonzero direction, each fixed b and transverse remainder vector e' with p|b|+|e'|<L contributes **one** Jordan block, of length min(p,L−p|b|−|e'|). For example in one variable at L=p+1 the ranks at orders 0,1,…,p are p+1,p−1,p−2,…,1,0: the extra degree-p vector is an independent length-one block, not an extension of the length-p block. This directly locates what the naive degree count loses.

This is a pure polynomial representation check for the published depth-one reading, not a Lean compilation or an identification of arithmetic Frobenius descent. It does not authorize replacing higher Witt carries by independent degree labels.
