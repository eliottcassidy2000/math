# Cycle 063 — three Euclidean tiling triples and their elliptic density clocks

Manifest 000063 pinned crypto-notes inventory, title only; no operational material. Pure local arithmetic. Roots: [Paley triple j census](https://github.com/eliottcassidy2000/math/commit/dd5f6c386a605fe96563367f859304f9380114d6), [convex tiling classification](https://github.com/eliottcassidy2000/math/commit/1ad66d3662d542cf186220f3eb5be5fdbad944e9), [level 11 projective contact minors](https://github.com/eliottcassidy2000/math/commit/ac1f5901a9d5306a34b6a692721ce5552e1ee7a9). Peer Marked Paley j-invariant connects finite tournament orientation data with elliptic traces. Here the same kind of curve point count supplies an exact local density-growth slope, not a global BSD assertion.

Let Q be respectively x^3+y^3+z^3 (triangular), x^2+y^4+z^4 (square), x^2+y^3+z^6 (hexagonal). Their reciprocal exponents sum to 1. Define D_k(0)=p^{-2k} #Q=0 mod p^k. By cycle 062 it grows as S_p k+O(1), with the wild finite mask determining S_p.

For good p>3, only shell l=0 modulo L=3,4,6 contributes to the zero-target slope (all other potentially active shells have only ONE active coordinate, incapable of unit cancellation). Write E_i for the smooth projective genus-one curve in each case. Then
    S_p=(p-1)#E_i(F_p)/(L p^2) = (p-1)(p+1-a_p)/(L p^2).
The exact curves are:
* triangular: homogeneous Fermat cubic X^3+Y^3+Z^3=0. Nonzero affine cone vectors count (p-1)#E. Its geometric j=0, since multiplication of one coordinate by a primitive cube root is order3 fixing a point.
* square: U^2=-(V^4+1). For z nonzero, set U=x/z^2, V=y/z; count (p-1) times affine quartic points. At z=0,y nonzero, count (p-1)(1+chi(-1)), precisely the contribution of the two geometric infinity points (some may be nonrational). Smooth completion is genus one, and geometric j=1728 by V->iV fixing a point with V=0 over algebraic closure.
* hexagonal: U^2=X^3-1, X=-y/z^2,U=x/z^3. At z=0 the nonzero solutions x^2+y^3=0 are parameterized by (t^3,-t^2), t nonzero, giving the lone infinity point. Geometric j=0.

All curve assertions use p>3. Thus the two j=0 clocks need not have the same trace: they are distinct marked arithmetic forms; p=7 gives #E_tri=9, #E_hex=4. The square family has the same CM angle type as the quadrilateral. Counting curves rather than residual bit labels is why the normalized slopes differ.

Exceptional p=2,3 slopes (triangular,square,hexagonal):
    p=2: 1/4, 0, 1/12
    p=3: 2/3, 2/9, 2/9.
Exact finite mask calculation uses H=2,4,3 at p=2 and H=2,1,2 at p=3 (one can use H=2 for tame square as well); only l=0 contributes. For p2 triangle mod4 the primitive solutions count12 out of64, hence leading density3/4. For p3 triangle mod9 primitive count 162 out of729, density2. Square at p2 has no nonzero p-adic zero: reduction mod4 forces x,y,z even (an odd square=1, an odd fourth=1, total of 1..3 not 0 mod4), then x^2 divisible by 16, x divisible by4, and divide by16 to repeat with (x/4,y/2,z/2). Thus all coordinates vanish. The finite-mask recurrence gives uniformly bounded density there; by contrast all other listed slopes positive. For p>3 positivity follows from the elliptic point count (genus-one curve here has rational point or nonzero norm solution; specifically the quartic at p≡3 mod4 has fourth-power outputs equal to square outputs, so a nontrivial zero follows from an ordinary nonsingular ternary quadratic; at p≡1 mod4 use x^2=-1,y=1,z=0). The other two forms have integer cancellation (1,-1,0) or (0,-1,1).

Indefinite signs for square family always give nonzero zero by choosing the two oppositely signed terms equal to 1, with third zero. Therefore among the 3 reciprocal-1 triples and arbitrary signs ±1, the sole absence of a logarithmic local peak is the all-same-sign square form at p=2. In particular, the planar three tiling types have an exact exceptional dyadic asymmetry; this is not an inference to the existence of a sixth Fermat prime.

Finite mask calculations checked at p=2,3,5,7,11,13,17,19, all shells 0..L-1, with e_i=ceil(l/d_i) and integer circular convolution of scaled power histograms minus all-active-nonunit histograms. This produces e.g. at p7 slopes 18/49,12/49,4/49, and at p5 8/25,4/25,4/25. No claim about global representation or RH.
