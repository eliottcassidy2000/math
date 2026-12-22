# Kummer character collision filtration is the actual all-depth integral socle flag

2026-12-22. Extends [Gauss's generic mod-4 collision theorem](https://github.com/eliottcassidy2000/math/blob/872014aaa7dffae695920760edb11dc7b9b48c9/research/gauss-universal-kummer-character-mod4-collision-no-invariant-lagrangian.md), [Weil's genus-17 top-socle identification](https://github.com/eliottcassidy2000/math/blob/6da090f00494140521caeb241b74980d34c7ab39/research/weil-kummer-genus17-generic-monodromy-top-socle-and-second-quotient-lines.md), and the [all-rank integrated character Smith formula](https://github.com/eliottcassidy2000/math/blob/d50c6bc2faad2fd30496ff88a305191c0174a329/research/gauss-simplex-kummer-all-rank-character-kernel-antipodal-face-smith.md).

Let k independent finite branch labels be marked on a simplex Kummer cover, with their sum at infinity. On the product of positive-genus character Jacobians A, identify V=A[2] with the direct sum of the named symplectic blocks V_S, indexed by finite support S⊆[k], |S|>=3 (include infinity exactly when |S| is odd). Write delta_ij,S for the pair class inside V_S. Let K be the geometric kernel of the full character isogeny A→J(C).

For each T⊆[k] containing i,j, define the *marked support sum*
```
eta_(ij,T) = sum_{S superset T} delta_(ij,S)
```
(genus-zero terms are zero). Let E_l span these sums with |T|<=l. Define E_0=E_1=0.

**Theorem.** For every 2<=l<=k-1,
```
dim E_l = sum_{t=2}^l [(t-1) binom(k,t)-binom(k-1,t-2)],
E_l^perp = E_(k-l),
E_l = K[2] intersect 2^(k-l-1) K.
```
The last equality identifies the entire actual integral socle flag, not just equal dimensions. It is geometric and does not require independent branch variables; the collision-operator statement below is for the generic family.

Moreover for each mod-4 collision operator N_ij, N_ij E_l⊂E_(l+1) and E_l+sum_{ij} N_ij E_l=E_(l+1) for l>=2. For odd k=2m+1, E_m is simultaneously isotropic for the symplectic pairing and all shear forms B_ij(w,z)=<N_ij w,z>, and is INCLUSION-MAXIMAL among such common isotropic subspaces. For k=5 this gives a maximal named 9-space, for k=7 a maximal named 84-space, and for k=9 a maximal named 545-space. No claim that these are maximum over all possible subspaces. For even k=2m, E_m is a Lagrangian and E_(m-1) is common shear-isotropic. The precise residual-chain admissibility must still be applied to a chosen quotient; not all subgroup extensions follow from isotropy alone.

## 1. Rank by a Boolean parity-hyperplane computation

Temporarily retain the unquotiented even-subset vector space W_S on every finite set S of size>=2, including genus-zero supports. For odd S, W_S=V_S (the infinity coordinate is determined by even parity). For even S quotient W_S by its all-ones vector to obtain V_S. Let W be their direct sum and Q its subspace spanned by these all-ones vectors on even supports; then V=W/Q.

The upper subset zeta map Z sends a vector in W_T to its zero-extension in ALL W_S, S⊇T. It is triangular with diagonal identity and is invertible over F2. Thus the span of the lifted E_l sums before passing to V is Z of the direct sum of W_T with |T|<=l, having dimension sum_{t=2}^l(t-1) C(k,t). Need its intersection with Q.

Represent an element of Q by coefficients c_S on even nonempty S. Under inverse zeta (equal to zeta mod2), its component on T is sum_{even S⊆T} c_S 1_S. For coordinate i∈T this is the evaluation at 1_T of the partial derivative of the squarefree formal polynomial
```
F(X)=sum_{even nonempty S} c_S prod_{j∈S}X_j.
```
The inverse zeta element is supported in layers <=l iff every such coordinate component vanishes for |T|>l. Put Y=1+X, G(Y)=F(1+Y). For fixed i, ∂_iG vanishes on y of support size <k-l in the other k-1 coordinates. By Boolean Möbius inversion this means its coefficients in degrees <=k-l-1 vanish. Taken over every i, G has no nonconstant monomials of degrees 1,...,k-l. Its constant remains free for setting F(0)=0.

Reverse the high-degree coefficients of G by complementary supports: define H(Z)=sum_{T≠empty} [Y^T]G · prod_{j∉T} Z_j, so deg H<=l-1. The condition that F has no odd-degree terms says exactly H vanishes on the parity hyperplane of points of weight k-1 mod2 (for an odd index S, [X^S]F=H(1_{[k] minus S})). The remaining F(0)=0 picks the unique constant of G; it imposes no further restriction.

Let b(Z) be the indicator of the opposite parity hyperplane, equal to one on weight k mod2. Every Boolean polynomial H vanishing on the first hyperplane has unique expression b(Z)h(Z_1,...,Z_(k-1)). Indeed on the second hyperplane the last variable is determined; outside it H=0. Its degree is deg h+1 for nonzero h, because the term Z_k h has this degree and no other Z_k term can cancel it. Therefore dim of this intersection is sum_{j=0}^{l-2} C(k-1,j). Subtraction gives the stated rank. This is the load-bearing Boolean parity constraint, not a raw count of character blocks.

## 2. Self-dual marking and action

The pairing between eta_(ij,T),eta_(ab,U) is zero unless the two pairs meet in exactly one label, and in that case equals 2^(k-|T∪U|) mod2. Thus E_l pairs to zero with E_(k-l), since such a union has at most k-1 elements. The rank formula has symmetric successive increments (at l and k+1-l), and E_(k-1)=V, so these annihilating dimensions are complementary. This proves E_l^perp=E_(k-l) integrally on the named F2 frame.

The rank-one block operator N_ab sends eta_(ij,T) to zero if pairs do not meet in one label, and otherwise to eta_(ab,T∪{a,b}). Thus it raises support depth at most one. Conversely every generator with a support of size at least three and at most l+1 comes from one with smaller support: remove one of its two pair marks and use the other mark and a third label as the source pair. Adding the old E_l gives E_(l+1) exactly.

For k=2m+1, E_m⊥E_(m+1), so E_m is symplectically and shear isotropic. If W⊃E_m has the same two isotropy properties, it is orthogonal to E_m and all N_ij E_m, hence to E_(m+1). By self-duality W⊂E_m. This proves inclusion-maximality. At k=2m, E_m=E_m^perp is Lagrangian and E_(m-1) annihilates the next layer, as claimed.

## 3. Identify E_l with the actual high-socle flag, not just the same rank

The key is the literal oriented arc between the marked finite branch labels i,j, avoiding all other branches. Choose lifts gamma_g on the full Kummer cover indexed by g∈F2^k. For each character whose support S contains i,j, choose its integral vanishing/pair cycle along the arc and back on the other sheet. Its integral transfer to the cover is the signed chain
```
sum_g (-1)^{S dot g} gamma_g.
```
The endpoints cancel because the corresponding character takes -1 on both branch inertias. This is also the formula for genus-zero support {i,j}: that cycle transfers to a homologically trivial class, which can safely be included in the summed homology class. For T containing i,j, sum these chosen integral source pair cycles over all S⊇T. The transferred chain coefficient at gamma_g is
```
sum_{S superset T} (-1)^{S dot g}
 = 0 or 2^(k-|T|) (-1)^{T dot g},
```
by Walsh on the complementary labels. Therefore the full transfer is divisible by 2^(k-|T|) as an actual integral homology class: dividing the closed chain by the common coefficient divisor still gives a closed integral chain. Omitting the genus-zero source does not change its transferred homology class. Its reduction mod2 on A is precisely eta_(ij,T).

Let Phi be the full character isogeny and H its source integer homology lattice. A class u/2 mod H lies in K[2]∩2^(j-1)K if and only if some integral lift u'≡u mod2 has Phi_* u' divisible by 2^j in target integral homology; then u'/2^j represents a kernel element with the stated multiple. The arc calculation gives E_l⊂K[2]∩2^(k-l-1)K. The known full character Smith multiplicity at exponent e is
```
c_e=e C(k,e+1)-C(k-1,e-1), 1<=e<=k-2.
```
These multiplicities are symmetric under e↔k-1-e; summing those with e>=k-l equals sum_{t=2}^l c_(t-1), precisely the Boolean rank just proved. Hence the inclusion is equality for every l. This is an independent direct geometric reason for the shape of the high-flag marks, valid on the star specialization as well as the independent branch field.

The generic Galois action on A[4] is generated by the actual marked collisions as in Gauss's theorem. The above filtration therefore gives named, canonical common shear-isotropic candidates for successive descent tests, even though no nonzero isotropic subspace is invariant under every N_ij. Common shear-isotropy is strictly weaker than invariance, and it must not be confused with rationality of all second torsion or with unrestricted rational factorization.

## Replays and archive synthesis

Exact Gaussian rank checks for k=3,...,9 at every l and complementary flag dimensions give 70 comparisons. Some nontrivial rank rows (l=2,...,k-1) are:
```
k=5: 9,25,34
k=6: 14,49,84,98
k=7: 20,84,174,238,258
k=8: 27,132,321,510,615,642
k=9: 35,195,545,993,1343,1503,1538
```
The rank derivation, integral arc proof and inclusion-maximality do not rely on this census.

Three historical ingredients:
- [Parity projector channel atlas](https://github.com/eliottcassidy2000/math/blob/45c5a01a2fed48cd149fc3ce08e77ec224508a3b/04-computation/parity_projector_channel_atlas_codex.py) treats complement parity and named Walsh observers as separate reads. Here the parity hyperplane of coefficient functions determines the exact relation space, while the complementary Walsh sum gives integral transfer divisibility.
- [Three-erasure Golay hyperplane exclusion](https://github.com/eliottcassidy2000/math/blob/45c5a01a2fed48cd149fc3ce08e77ec224508a3b/research/shannon-elliptic-three-erasure-golay-hyperplane-exclusion.md) separates rank of a global bank from rank remaining in a specifically constrained hyperplane. The Boolean dimension calculation above likewise lives on a named parity condition, not an aggregate marginal rank.
- [Tournament Hall–Smith Ferrers all-loss-layer compression](https://github.com/eliottcassidy2000/math/blob/45c5a01a2fed48cd149fc3ce08e77ec224508a3b/05-knowledge/results/tournament_hall_smith_ferrers_compression_extremal_loss_20261210.md) retains loss at each cumulative Smith level instead of just total determinant. Here the support-size filtration labels precisely those cumulative high kernel layers.

The proof identifies a genuine geometric flag but does not prove global absolute shtuka existence, rationality of complete arithmetic chains, or Galois-module splitting of higher torsion.
