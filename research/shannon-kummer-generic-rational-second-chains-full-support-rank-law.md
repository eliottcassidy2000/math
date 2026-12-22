# Generic rational second Kummer quotients from the full support flag

2026-12-22. Combines [Hadamard's actual residual-kernel admissibility criterion and even-hyperedge shear code](https://github.com/eliottcassidy2000/math/blob/0bdbfcd5b7cf13650acf1dc41b46c383cc1d43bd/research/hadamard-kummer-even-hyperedge-generic-galois-shear-rational-second-kernels.md) with [the full Boolean support flag identified with the actual integral socle](https://github.com/eliottcassidy2000/math/blob/ac57301fd0c43575d09d0abbb519b5a1a595f998/research/shannon-kummer-all-rank-boolean-support-collision-socle-flag.md).

Work over the independent named complex branch function field. Let k>=5, g=1+(k-3)2^(k-2), V=A[2], and K the geometric full character-isogeny kernel, containing V. The mod-4 collision operators are N_ij and shear forms B_ij. Define
```
ell=floor((k-1)/2), D=E_ell, d=dim D.
```
The earlier support flag theorem gives D ordinary isotropic and common shear-isotropic, D⊂E_(k-2)=K[2]∩2K, with rank:
```
k=2m+1: d=g-[m²/(m+1)] C(2m,m);
k=2m:   d=g-[(m-1)(2m+1)/(2(m+1))] C(2m,m).
```
This code uses linked named support indicators (including odd support gates), not just an even-hyperedge polynomial payload. It improves the k=7 edge-only rank 20 to 84 and the k=9 even-hyperedge rank 160 to **545**. For odd k it is inclusion-maximal among common shear-and-symplectic isotropic subspaces, although no global maximal-dimension claim is made. For even k it is the largest whole layer of the canonical support flag with this property.

**Theorem (rank-graded exact subfamily).** For every 0<=w<=d the exact number of marked rational, remaining-kernel-admissible first-two-step chains whose second Lagrangian has projected space W contained in D and dim W=w is
```
Q_{g,d}(w) = [d choose w]_2 Lag(g-w) 2^(w(w+1)/2).
```
This exhausts the specified canonical code subfamily but not all possible rational chains. In particular there are explicit full-rank projected spaces of dimension d, with actual residual kernel compatibility. Every first Lagrangian has the lower bound Lag(dim(L∩D)) rational second choices. The complete rank-graded formula includes all first L, not just those that contain D.

## Why the kernel filter is satisfied

All source 2-torsion is rational. With first Lagrangian L⊂V, B=A/L, the natural projection B[2]→L has kernel V/L. The image of (K/L)[2] is L∩(V∩2K), and K⊃V makes its vertical part all of V/L. Thus every Lagrangian of B[2] projecting onto W⊂L∩D is contained in the actual remaining kernel, since D⊂V∩2K. This is exactly the admissibility argument in Hadamard's note and is independent of the generic shear criterion.

Every Lagrangian above W has vertical part W^ann and is a symmetric graph after choosing a section; there are 2^binom(w+1,2) such choices. All are Galois stable over the universal complex branch field because every named B_ij vanishes on W×W. There is no requirement that the entire B[2] be rational; indeed Gauss's generic obstruction still applies to all full first Lagrangians.

Count first choose the actual w-dimensional W inside D by [d w]_2, then choose a Lagrangian L containing W by Lag(g-w) in W^perp/W, then choose its second lift. Each marked chain gives its own unique W, so there is no overcount across these fibers. This proves the exact subfamily count. If L is fixed, summing over its admissible W subset gives Lag(dim(L∩D)) by the q-binomial expansion.

For k=5, g=17,d=9, summing Q gives exactly
```
27436266162873101528005693111294997297239556625.
```
This is 1.007837812699888 times Lag(17). The full projected rank-d count within this family is 5742256987555167102566400. The smaller count obtained by considering only first L containing D is a different statistic.

## Rank and asymptotic coverage of the support flag

For odd k=2m+1, self-duality gives 2g=dim E_m+dim E_(m+1). Their difference is the single Smith multiplicity e=m:
    m C(2m+1,m+1)-C(2m,m-1) = [2m²/(m+1)] C(2m,m).
This proves the odd rank formula. For even k=2m, E_m is Lagrangian; subtract the increment (m-1)C(2m,m)-C(2m-1,m-2) to get the even formula. E_m itself fails shear-isotropy in the even case: split all labels into disjoint T,U of size m, take i in T,j in U, choose a in T minus i and b in U minus j. Pair N_ij eta_(ia,T) with eta_(jb,U). Exactly the full label union survives, giving 1. Thus the chosen even layer is sharp among the whole E flag.

Stirling gives
```
d/g = 1 - 1/sqrt(pi m) + O(m^(-3/2)), k=2m+1,
d/g = 1 - 2/sqrt(pi m) + O(m^(-3/2)), k=2m.
```
So this explicit common-shear-isotropic code approaches full symplectic half-dimension, with two distinct parity-dependent Gaussian deficits. This does not imply a rational full 2-torsion quotient: the canonical code is not invariant under all displacement maps.

## Two different measures on this descent metagraph

From the rank-graded count,
```
Q(w)/Lag(g)
 = 2^{-w(g-d)} * G(d,w) * P(g-w)/P(g),
G(d,w)=prod_{i=1}^w (1-2^{-(d-w+i)})/(1-2^-i),
P(a)=prod_{i=1}^a(1+2^-i).
```
(The leading exponent uses the full first/second weights, not just choosing W.) The prefactor is uniformly bounded in g,d,w. Hence the average number of code-subfamily second choices above a uniformly chosen first L is 1+O(2^-(g-d)), and the projected rank among uniformly chosen complete two-step chains in this subfamily is overwhelmingly zero as k grows. In contrast, deliberate selection of first L containing D gives huge projected ranks all the way to d, with Lag(g-d)·2^binom(d+1,2) distinct full-rank chains. The count of these is 2^[g(g+1)/2-d(g-d)+O(1)].

So the available rank d is almost g but the cost of achieving it through an actual first quotient is exponentially rare under unconditioned sampling. This is precisely the distinction between a complete metagraph's available pointed fibers and the first-intermediate sampling law. The proof does not assume an arithmetic distribution of actual first quotients.

## Three archive routes

- [Hadamard's full support predecessor, even hyperedge Reed–Muller code](https://github.com/eliottcassidy2000/math/blob/0bdbfcd5b7cf13650acf1dc41b46c383cc1d43bd/research/hadamard-kummer-even-hyperedge-generic-galois-shear-rational-second-kernels.md) supplies the physical second graph and its real residual-kernel filter. The new canonical flag uses named pair sums over all containing supports rather than only even polynomial subsets, yielding the stronger rank.
- [March metagraph quotient weighting](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f) motivates the difference between measuring actual continuation fibers and choosing first nodes uniformly.
- [October symplectic F1 skeleton and coupling strata](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/05-knowledge/results/session96_sha_pairing_growth_20261029/f1/SYMPLECTIC_SKELETON_AND_GLUE.md) gives the exact Lagrangian and paired-coupling counts; using the actual flag D as the required projection makes those counts apply to genuine admissible kernels here.

The underlying rank/transfer and isotropy proof is all-depth. Fixed-field star specialization, arithmetic twists, descent through third and later quotient rungs, and global shtuka existence remain separate.
