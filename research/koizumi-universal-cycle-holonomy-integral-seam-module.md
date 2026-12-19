# A universal integral module for the two cycle seam signs

The [two-seam Smith presentation](https://github.com/eliottcassidy2000/math/blob/6f6bbfa2df5c84e50b3bd1ef48290dec2787bf9f/research/koizumi-cycle-both-seams-full-integral-smith-law.md) can retain a symbolic seam u, rather than making two independent substitutions. Let h=2m be the cycle length, n odd the height, d=gcd(m,n), and q=n/d. In one of the two parity sectors left by strip-layer elimination, the universal module is
```
M = Z[u,u^(-1),t]/(t^m−u, S_n(t)),
S_n(t)=1+t+⋯+t^(n−1).
```
Here the seam is propagated reciprocally on reverse steps, as for a rank-one cyclic local coefficient system. It specializes to adjacency of the symmetric signed graph at u=±1; the symbolic operator itself need not be symmetric. The exact integral decomposition, with u still acting, is
```
M ≅ (Z[u,u^(-1)]/(u^q−1))^(d−1)
     ⊕ Z[u,u^(-1)]/S_q(u).
```
In particular its Fitting polynomial is (u^q−1)^(d−1) S_q(u)=(u^q−1)^d/(u−1). Both seam laws follow by substituting a sign in the same relation, not by comparing determinants after the fact.

## Build the decomposition integrally

Eliminating u identifies M with Z[t]/S_n(t), with u acting by multiplication by t^m. This elimination is valid for u invertible because t^n=1 already in the quotient. Present Z[t]/S_n(t) as the cyclic permutation lattice on n slots modulo its single norm vector: in Z[t]/(t^n−1), the submodule generated additively by S_n(t) is a rank-one invariant lattice. Multiplication by t^m splits the n slots into d orbits of length q. Choose one origin in each orbit so each is the same cyclic u-module A=Z[u,u^(-1)]/(u^q−1). The norm is `(S_q,…,S_q)`. A single unimodular integer change among the d blocks, commuting with u, takes it to `(S_q,0,…,0)`. Quotienting gives the displayed decomposition. The block origins are a choice; the u-module and the seam specializations are not.

For any commutative coefficient ring R and any chosen unit η∈R, the specialized one-parity presentation consequently has cokernel
```
(R/(η^q−1))^(d−1) ⊕ R/S_q(η).
```
At η=1 this is R^(d−1) plus R/(q); at η=−1 the last summand vanishes and the others become R/(2), since q is odd. At a primitive q-th root η≠1, both displayed relations vanish, giving d free slots over the coefficient ring containing η. The formula is an integral presentation, not a weighted matching bijection for arbitrary η.

## Keep the two signs in a single overlap ring

Over B=Z[u]/(u²−1), the first summands become B/(u−1), since q is odd. Also S_q(u)=(q+1)/2+(q−1)u/2 there, and multiplying this relation by (u−1) gives (u−1) itself. Thus the last summand is B/(u−1,q). The simultaneous signed module is supported entirely on u=1 before specializing:
```
M ⊗ B ≅ (B/(u−1))^(d−1) ⊕ B/(u−1,q).
```
The negative fiber persists as d−1 order-two bits because the equations u=1 and u=−1 meet at 2. Equivalently the image of the simultaneous module in the product of its positive and negative fibers is the graph of reduction modulo 2 of the d−1 free slots, with the odd q-torsion appearing only on the positive side. This is an exact overlap obstruction, invisible over Z[1/2].

The [Mac Lane coherence versus optimal-cost comparison](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) asks to compare marked lifts in a shared ring; the [Tate integral thickness contrast](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) distinguishes support from multiplicity; and the [marked pencil Smith comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) retains the actual interaction between fibers. This toy seam calculation makes all three distinctions in one named module; it is not a construction of an arithmetic shtuka.
