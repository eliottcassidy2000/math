# An elliptic tournament with three different intrinsic symmetry layers

The [arithmetic tensor geometry survey, §§1–3](https://arxiv.org/abs/2612.21913v1) separates the cost of named information from the cost of sharing it. Here a local example gives three exact symmetry layers for the same edge register. The rank is a rational linear readout cost, not the survey's asymptotic tensor price.

Let E: y²=x³+b over F_q have characteristic >3, b≠0, a primitive cube root ζ in F_q, and prime point count ℓ≥7. The automorphism (x,y)↦(ζx,y) has at most three fixed points, including infinity, so on the cyclic group A=E(F_q) it acts faithfully as H=C₃. This gives 3|ℓ−1. The argument below works for any odd-order subgroup H of Aut(A), with A cyclic of odd prime order.

## Exact tournament groups, including reversals

Put d=|H|. The nonzero differences break into (ℓ−1)/(2d) pairs of opposite H-orbits; they are distinct since −1∉H. Choose one orbit in each pair to form S. Put P→Q exactly when Q−P∈S. This gives precisely 2^((ℓ−1)/(2d)) H-compatible labeled orientations. All translations act, hence the tournament group is transitive of prime degree. It cannot be doubly transitive because it preserves orientation. The [Burnside prime-degree theorem](https://arxiv.org/abs/math/0310200) forces the group into AGL(1,ℓ), with the given translations as its unique Sylow ℓ-subgroup. In particular the group uses exactly the multipliers stabilizing S; write D for this cyclic subgroup. Reversers are exactly the negative of these multipliers, followed by arbitrary translations: negation reverses all arrows, and the composite of two reversers preserves them.

It is always possible to make D=H. In the cyclic quotient F_ℓ^×/H of even size m, choose m/2 consecutive powers of a generator. Negation shifts by m/2, and the half-interval has just one start in the cyclic order, so it has no nontrivial period. More generally, for odd d|e|ℓ−1 the exact number with |D|=e is

    sum over odd j dividing (ℓ−1)/e of μ(j) 2^((ℓ−1)/(2ej)).

Indeed an orientation invariant under the unique subgroup of order ej has one bit for each paired orbit, and Möbius inversion over odd divisors subtracts larger stabilizers. These counts are on the same named point set, not isomorphism-class counts.

## The ordinary tower fills the missing multipliers

For any nontrivial D of order e, write G_e=A⋊D. Its translation subgroup A is characteristic, as the unique Sylow ℓ-subgroup. Restrict an automorphism of G_e to A, giving a multiplier u∈F_ℓ^×. The induced automorphism on D=G_e/A must be the identity: the faithful action D→Aut(A) is unchanged by conjugating with u because Aut(A) is abelian. Thus an automorphism sends a generator (0,v) of the complement to some (t,v). For every t there is exactly one w with t=(1−v)w. Conjugation by the affine map x↦ux+w realizes the given images on both generators and is unique. This proves

    G_e  →  Aut(G_e) = A⋊F_ℓ^×  →  Aut(A⋊F_ℓ^×) = A⋊F_ℓ^×.

The second arrow is an actual inner isomorphism by the same proof. Therefore the centerless tower first stabilizes at rung one for the odd tournament group. Its intermediate direction-reversal group is G_(2e); it contains the curve's ±H action without conflating it with orientation preservation. The tower is for an ordinary finite group, not the geometry's automorphism functor.

## What the signed local rank sees

Let f(0)=0 and f(x)=1 or −1 on S or −S respectively. The signed matrix M_(P,Q)=f(Q−P) is circulant in any additive coordinate. Its constant eigenvector is killed, and none of the other ℓ−1 eigenvalues vanish: if a nontrivial ℓ-th root vanished in sum_x f(x) z^x, that polynomial, of degree at most ℓ−1, would be a multiple of 1+z+...+z^(ℓ−1) over Q. This would force f to be constant. So the least dimension of an exact rational linear factorization is ℓ−1 (also over R). For D-invariant sources and destinations, the orbit subspace has dimension 1+(ℓ−1)/e, M preserves it, and its only kernel is the constants. The corresponding restricted rank is exactly (ℓ−1)/e; summing on the destination orbit instead of reading its mean rescales by an invertible diagonal and leaves rank unchanged. Thus unmarked full rank cannot distinguish accidental extra multipliers, while the *orbit-marked* price measures their size. This rank statement does not assert a lower bound for nonlinear or approximate protocols.

## Small audited curves

For (q,b,ℓ)=(7,3,13), (13,2,19), (31,3,43), a direct recount of point pairs plus infinity yields the displayed ℓ. The compatible C₃ orientation banks respectively have: four with e=3; six with e=3 and two with e=9; 126 with e=3 and two with e=21. To replay, form H as the cube roots of 1 in F_ℓ, pair its nonzero multiplicative orbits with their negatives, enumerate the binary choices, and count the multipliers carrying S onto itself. The 19-point example is the first of these with an accidental larger subgroup: signed rank remains 18, but the orbit ranks become 6 versus 2. The exact-retention choice gives ordinary, signed and tower group orders 57, 114 and 342. No point count here is a global rank statement about a curve over a number field.
