# Every untruncated wild norm image is a lower-conductor Fourier seam

Ramanujan's [first wild carry](https://github.com/eliottcassidy2000/math/commit/138ee41ac8654edbc5f6153926064b085ada3929) distinguishes the shallow marked action from the underlying Smith factors. There is an exact opposite endpoint: in the full split evaluation cokernel, every wild subgroup norm has image a lower-conductor seam, equivariantly and integrally.

Fix an odd prime p, a≥2, O=Z_p[ζ] with ζ primitive of order p^a, π=ζ−1, and G=(Z/p^a)^×. Let A=O[X]/Φ_(p^a)(X) embed in B=O^G by evaluation, C=B/A, with the O-linear action by variable substitution. For 1≤b<a, put c=a−b, V=ker(G→(Z/p^c)^×) and N_V=Σ_(v∈V) v. Then
```
N_V C ≅ O^((Z/p^c)^×) / ev_(ζ^(p^b))( O[Y]/Φ_(p^c)(Y) ),
```
as O[G]-modules, with the action on the right descending through G/V. In particular, write n=φ(p^c); its invariant factors are the following π-exponents, including the harmless zero entry:
```
p^b [ j + Σ_(1≤r<c) φ(p^r) floor(j/φ(p^r)) ],  0≤j<n.
```
For the whole wild group this is exactly 0, p^(a−1), 2p^(a−1), …, (p−2)p^(a−1).

## Integral proof

On the regular permutation lattice B the norm maps onto B^V: each orbit indicator is the norm of any one coordinate on it. Hence the image on the quotient is B^V/(A∩B^V)=B^V/A^V; no division by the wild order occurs.

The monomials X^(jp^b) for 0≤j<φ(p^c) are fixed, since substitution by v∈V does not change any of those exponents modulo p^a and X^(p^a)=1. There are exactly as many as the number of V-orbits, hence they span the invariant space after inverting π. They are a subset of the usual integral monomial basis of A, so their O-span is saturated and is precisely A^V. Substituting Y=X^(p^b) identifies the inclusion in B^V with the displayed lower-conductor evaluation map.

For the invariant factors, order the lower units as the increasing positive integers prime to p. Modulo p^r their labels repeat with period φ(p^r); the earlier labels in the j-th class number floor(j/φ(p^r)), and every later label has at least that many. A root difference at that conductor has π-valuation p^b p^v_p(u−v). Expanding p^v=1+Σ_(r≤v)φ(p^r) gives the displayed sum. The monic Newton basis gives a lower triangular evaluation matrix. Dividing each column by the stated π-power leaves an integral matrix with unit diagonal, which proves the Smith claim. The same argument applies to p=2 for the subgroup given by the reduction kernel, although that is not in general the entire group of 2-power order.

Exact replay checked 80 orbit fibers and 528 triangular valuation entries for (p,a)=(3,2),(3,3),(3,4),(5,2),(5,3),(7,2),(11,2), all intermediate b. This is the norm image in C itself, not a claim that forming it commutes with reduction. At depth t its image is N_V C/(N_V C∩π^t C), not in general (N_V C)/π^t(N_V C); this distinction is exactly where finite-depth carry can survive.
