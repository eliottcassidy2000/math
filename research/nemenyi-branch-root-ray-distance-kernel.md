# Root changes in the extreme-ray cone are an exact tree distance kernel

Continue the [all-ray classification](https://github.com/eliottcassidy2000/math/commit/d76c56ea1625a4ce50407dd9427c8668d8180b77) (also independently derived in [this proof](https://github.com/eliottcassidy2000/math/commit/e3bc7a74a7ef83e4972a136ea640501dc3f3d332)). Fix r>=3 and a connected active subtree S of the physical binary-word tree. The extreme-ray classification means the nontrivial degrees of S are 1, 2, and >=r+1, with at least one high-degree vertex. Suppress each relay of degree 2 and discard the terminal leaves; the remaining tree B on m high-degree splitter vertices is the **splitter skeleton**. Every possible choice of splitter root in B gives exactly one extreme ray with this active subtree, and all have the same sign support.

Set s=r-1 and let d denote distance in B. For root u, normalized total1, the weight at splitter v is exactly

    w_u(v) = (r-deg_S(v))/r * s^(-d(u,v)),

and the weight at any terminal leaf reached from v without another splitter is s^(-d(u,v))/r. Relay vertices have weight zero. This follows by propagating the equal division by r-1 at every nonroot splitter; the root itself splits into 1/r branches. In particular the same formula holds at v=u, including the root sign.

Let E(u)=eccentricity in B. Primitive total r s^E(u); define the primitive amplitude matrix A with row v and column u by

    A_(v,u)=s^(E(u)-d(u,v)).

The primitive leaf weight of the ray rooted at u is this amplitude at its attaching splitter; its primitive splitter weight is (r-deg_S(v)) times that amplitude. Thus A is the exact marked change-of-root register, independent of private relay lengths and terminal multiplicities.

## Exact determinant and local Smith factors

Write t=1/s and K_(v,u)=t^d(v,u). Then A=K diag(s^E(u)). The tree-distance kernel has determinant (1-t^2)^(m-1). Proof by induction: if v is a leaf of B adjacent to w, replace row v by row v minus t row w; every off-diagonal entry vanishes and its diagonal becomes 1-t^2. Delete v and repeat. The same elimination using columns also diagonalizes K to diag(1,1-t^2,...,1-t^2) over any ring in which t is defined. Therefore

    det A = (s^2-1)^(m-1) s^(sum_u E(u)-2(m-1)).

This includes the single splitter case A=(1). In particular all root rays with a fixed active subtree are linearly independent, even though they have the same exact sign support. For any prime p not dividing s, the localized Smith list is 1 followed by m-1 copies of the p-primary part of s^2-1; the row elimination and diagonal scales are invertible over Z_p. At primes not dividing s(s^2-1) the amplitude lattice is saturated. Thus only primes dividing (r-2)(r-1)r can obstruct saturation of this normalized root-amplitude register. This is not a statement about the unrescaled splitter-weight lattice: those rows have additional factors r-deg_S(v), and repeated leaf rows introduce further restrictions.

The inverse kernel is itself sparse:

    (1-t^2) K^(-1) = diag(1+(deg_B(v)-1)t^2) - t Adj(B).

Indeed, for fixed v and u != v, exactly one neighbor of v lies toward u, giving its K entry t^-1 K_vu; all other neighbors give t K_vu. Multiplying cancels the off-diagonal entry. At u=v the diagonal reduces to 1-t^2. This makes the root amplitude read equivalent to a local tree operator plus the eccentricity scaling.

## Root move and exact denominator spectrum

Moving the root across a skeleton edge multiplies normalized amplitudes by s on the new-root side and by 1/s on the old-root side. Hence the only multiplicative local changes are s and 1/s (a named seam rather than a modular alias). For primitive rays the extra global scale is s^(E(new)-E(old)). The eccentricity changes by at most one across an edge.

For a tree, eccentricity equals radius plus distance to the center set (single center or two adjacent centers). Therefore the number of extreme rays having primitive total r s^(R+j) on this same active subtree is exactly the number of splitter vertices at distance j from the center of B. Minimum primitive total is r s^R, maximum r s^diam(B). The root spectrum is a literal shell read of the contracted tree. Again the topology of S (including relay paths) and its normalized denominator geometry are not the same observer.

Example r=3, B is a path of three splitters: E=(2,1,2), A=[[4,1,1],[2,2,2],[1,1,4]], determinant18, Smith (1,3,6). Primitive totals 12,6,12; a reroot can double one side's normalized weights and halve the other while preserving every local inequality. For r=4 the corresponding amplitude determinant is 192, prime factors 2 and 3 as the formula predicts.

## Cross-session links

- [AS-C13 Berggren/Farey spine and Moore branching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/moore-cycle-vs-branching/archive-notes.md): parent-plus-three now gives a marked root-move factor 2, while intrinsic depth counts splitters rather than relays.
- [AS-C18 period vs cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md): factorization of the integral root register is not an orbit period; the localized Smith list is read from an actual amplitude matrix.
- [AS-C14 modular two-three order-six fork](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/torsion-quotient-forks/archive-notes.md): for r=3 the distinguished saturation primes are exactly 2 and 3, but the operator is a tree distance kernel, not an abstract group automorphism.

This gives an exact root-to-root structural dictionary, not a general proof of Collatz descent, Moore existence, or Erdős #151.