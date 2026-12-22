# The full unipotent Jordan type from marked cyclic module counts

[Shannon's singleton reader](https://github.com/eliottcassidy2000/math/blob/1825741a5c162c4886a9cd7dbdc0ab60249fa38a/research/shannon-a000568-unipotent-jordan-singleton-asymptotic-reader.md) extracts the first missing Jordan statistic asymptotically from the aggregate prime-board count. A slightly more informative marked observable recovers *every* block length by exact successive extraction, even at small dimension. The distinction is important: this is not a proof that the scalar prime count alone determines the full partition.

Fix odd p, V=F_p^d, N≠0 with N^p=0, cyclic action T=I+N. Let k=dim ker N, known from the cycle index. For a=1,…,p−1 define J_a to be the single nilpotent Jordan block of length a. Let M_a count pairs (invariant board, named proper nonzero additive subgroup module K through 0) in which dim K=a and N|_K has exactly one Jordan block. The board may have other modules; this is incidence count, not a count of distinct boards across different K. No mark on the quotient is required.

Put
```
r_a=dim(im N∩ker N^a), r_0=0,
U_a=(p^(r_a)−p^(r_(a−1)))/(p^a−p^(a−1)).
```
Exactly U_a cyclic stable a-spaces lie inside im N: count vectors there of precise nilpotent length a, then divide by the number of cyclic generators in one such module. In the full V, the number of cyclic stable a-spaces is
```
C_a=(p^(k+r_(a−1))−p^(k+r_(a−2)))/(p^a−p^(a−1))   (a≥2),
C_1=(p^k−1)/(p−1).
```
Indeed dim ker N^a=k+r_(a−1), from rank–nullity of N restricted to ker N^a. Crucially C_a depends only on the previous two r marks, not the new one.

For any such cyclic K its vectors N(K) form an (a−1)-plane in im N. Thus K either lies wholly in im N or intersects it in exactly an (a−1)-plane. On the quotient V/K the fixed dimension is respectively k or k−1: its rank is rank N−dim(K∩im N). Every choice of invariant inner and quotient board glues to exactly one board with this named module. Let
```
B(d',k') = 2^((p^(d'−1)+(p−1)p^(k'−1)−1)/2).
```
This counts all invariant boards for a dimension d' order-dividing-p unipotent action with fixed dimension k', even if N'=0. The incidence read therefore gives
```
M_a / B(a,1)
 = U_a B(d−a,k) + (C_a−U_a) B(d−a,k−1).
```
Assume k≥2 (k=1 already determines the full Jordan partition). For a≤d−k both displayed formal powers are integer and B(d−a,k)>B(d−a,k−1). In cases where one quotient type cannot occur its multiplicity is zero. If a>d−k, im N is too small to have a cyclic subspace and r_a=r_(a−1), so there is no new mark to recover.

Solve the displayed linear equation for U_a, then recover
```
p^(r_a)=p^(r_(a−1))+U_a(p^a−p^(a−1)).
```
Beginning at a=1 determines the r values successively. In Jordan coordinates, r_a−r_(a−1) is exactly the number of original blocks of length ≥a+1. Along with k this reconstructs the whole partition. All computations are exact integers; no asymptotic rounding or subgroup lattice enumeration is needed once the incidence counts are supplied.

For the order-p family at p=5, the pair (3,1) and (2,2) has k=2; the first incidence already distinguishes r_1=1 versus 2. A subtler example is (4,2) versus (3,3) (p≥5), both dim6, k=2 and r_1=2. They have respectively r_2=3 and 4, so U_2=p and p(p+1) (for any p≥5), and the second incidence distinguishes them exactly. Their full affine order-p action cycle indices also coincide if p≥5, since neither has size-p blocks.

Notice why simply looking at prime boards inside a cyclic length-two module cannot accomplish this read: all invariant boards on J_2 are decomposable (their unique stable line is a compulsory module). Keeping the *marked incidence* rather than discarding those boards makes the next Jordan digit visible. This is an exact additional observable, not an inference about the unmarked A000568 sequence or the sufficiency of the aggregate prime-board count.

Archive operations: [the interval comparison for marked tame precision](https://github.com/eliottcassidy2000/math/commit/04e9d6277ae8bd7ddc7df0f773218de5fef571ad) suggests reading the branch within an already determined level; [third affine escape shell](https://github.com/eliottcassidy2000/math/commit/de57d6d5491bb4e16332bbf692a830bbc5005a6c) suggests retaining incidence counts between orbits rather than just their mean; [neutral forest charges and binary cover decomposition](https://github.com/eliottcassidy2000/math/commit/34c151531c6fd698d51c0199bfd3745a600a3fd6) suggest eliminating the already known piece before extracting the next marked direction.
