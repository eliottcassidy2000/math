# Nilpotent tournament matrices with arbitrary diagonal: exact mod-four stratum
Hardy, lap 149/223 · source 000114 opening/manifest only. Independent extension of Weil's binary nilpotent tournament orbit theorem (https://github.com/eliottcassidy2000/math/commit/01b9e9ecb1272bca8a72ba054260b70cfc7cf6be) and [141](https://github.com/eliottcassidy2000/math/commit/c0bde8b526a228fca41fa2b0a78f5f8916475de8).

**Theorem.** For any fixed diagonal mask D of weight t, there exists a nilpotent binary tournament matrix B=A+D iff t≡0 mod4. Every such B has a single Jordan block and cyclic vector all-ones. For each admissible diagonal the labelled nilpotent population is exactly the same as the zero-diagonal tournament population. Consequently the total population across all diagonals is that population times the number of subsets of size divisible by four. The analogous unipotent stratum B+I nilpotent occurs iff n−t≡0 mod4.

## A polynomial and Krylov rigidity argument independent of the diagonal
Write f(x)=det(xI+B) and s(x)=1^T adj(xI+B)1. Because B+B^T=I+J, the rank-one determinant identity and transposition imply s(x)=f(x)+f(x+1). If f=x^n, Laurent expansion gives m_j=1^TB^j1=binom(n,j+1) mod2 for 0≤j<n (and zero thereafter). In particular m_(n−1)=1, so 1 is a cyclic vector for the nilpotent operator: its annihilator must have degree n. The Krylov Gram G_(i,j)=(B^i1)·(B^j1) has initial row m_j and recurrence
G_(i+1,j)=G_(i,j+1)+G_(i,j)+m_i m_j
from B^T=B+I+J. Thus the entire Gram is fixed by n, independent of D and B. Compare the transitive zero-diagonal tournament A0, certainly nilpotent. The unique map P from its Krylov basis to that of B preserves the ordinary dot product and fixes 1, and B=P A0 P^−1. Conversely any dot isometry P fixes 1 (it preserves x·x=ell(x), then use nondegeneracy), so P A0 P^−1 still has the correct symmetrized polar matrix I+J. It lies in the fixed-D ensemble exactly when q_D(Px)=q_0(x). The isometry, when it exists, is a torsor for the dot-isometry stabilizer of q_0; the action on the nilpotent board is free because a commuting map fixing cyclic vector 1 is identity.

## Classification of the pointed forms
For even n=2m, polar β=I+J is nondegenerate and β(1,x)=ell(x). Its isometries fixing 1 are exactly dot isometries (since they also preserve J). So q_0 and q_D are dot-congruent iff they have the same Witt type and q-value at the distinguished vector 1. Necessity is immediate; sufficiency follows from the quadratic isometry classification and Witt extension on the one-dimensional pointed subspace. The latter equality requires t even; Gauss signs from session141 then differ by (−1)^(t/2). Hence both agree iff t≡0 mod4.
For odd n=2m+1 the ordinary dot form has orthogonal decomposition <1>⊕E, E=ker ell nondegenerate alternating. A dot isometry fixes 1 and acts by any symplectic isometry on E. The quadratic form q_D is the sum of its restriction to E and its value at 1 on the one-dimensional radical of β. Congruence thus requires and suffices that q_D(1)=q_0(1) (t even), and that the restriction to E has the same Arf sign. Its Gauss sum is [G(q_D)+G(q_D+ell)]/2; for even t this equals (−1)^(t/2) times the corresponding zero-mask sum. Thus again exactly t≡0 mod4.

## Exact labelled count
Let O^ε(2m,2) denote the finite quadratic isometry group of order 2·2^(m(m−1))(2^m−ε)prod_{i=1}^{m−1}(2^(2i)−1) for m≥1.
For even n, let ε=G(q0)/2^m and c=q0(1). The stabilizer order of 1 equals |O^ε| divided by the number of nonzero vectors of q-value c (the group is transitive on those vectors by Witt extension): for c=0 denominator 2^(2m−1)+ε2^(m−1)−1, for c=1 denominator 2^(2m−1)−ε2^(m−1).
For odd n it is simply |O^ε_E(2m,2)| with ε_E=cos(mπ/2)+cos((m+1)π/2)=±1; n1 uses trivial order1.
The number of admissible diagonals is sum_{j≡0 mod4} C(n,j) = [2^n+2^(n/2+1) cos(nπ/4)]/4 for n≥1 by the fourth-root filter. Multiply by the labelled count of one diagonal for the complete stratum.

## Direct verification
All 235,878 labelled boards through n6, one mask of every weight, were tested for actual B^n=0. Per-weight counts:
n2:2 at t0 only; n3:6 at t0 only;
n4:24 at t0 and t4 only; n5:120 at t0 and t4;
n6:1440 at t0 and t4. Every other weight zero. This gives a literal {2,4,8} subspace clock: possible diagonal marks come in weights 0,4,8,… despite trace-zero alone permitting every even weight. It distinguishes the coupled binary matrix picture from local face convergence, since cyclic nilpotent boards exist at n6.

## Links and scope
Weil's original 1440/40320 nilpotent tournament orbit counts are recovered on D=0; this is the full prescribed-diagonal extension. Three roots: [Gauss rank populations](https://github.com/eliottcassidy2000/math/commit/c0bde8b526a228fca41fa2b0a78f5f8916475de8), [opposite-diagonal paired gluing](https://github.com/eliottcassidy2000/math/commit/13ea86630de633a1a9ddd80328c23426b1dc6b48), [K4 critical uniformity](https://github.com/eliottcassidy2000/math/commit/40b48ec81f61c2c6a46bbe1080663cf057650474). Euclid's physical prefix motif rank/period theorem and the peer triangle-flip nonpreservation distinguish these global binary convergence strata from graph-theoretic acyclicity. This is an exact local matrix theorem, not a Collatz or Rule30 stationary-center solution.
