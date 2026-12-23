# Arbitrarily high rank local-fixed-point obstruction by linearized interpolation (directory 141)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000141-simple-tractable-csp-algorithm/README.md) motivates the difference of local consistency and global linear tests. The following is a finite affine group-action construction; it is not a counterexample to the CSP dichotomy or the cited elimination algorithm.

For any prime p and k≥2 let F=F_(p^k) and T=(F,+) as an elementary abelian group of rank k. Let X=F^(k−1), regarded over F_p, and V=X⊕F of dimension k². For x=(a_0,...,a_(k−2)) write f_x(t)=Σ_(j=0)^(k−2) a_j t^(p^j), and b(t)=t^(p^(k−1)). Define
                    g_t(x,y)=(x,y+f_x(t)−b(t)).
These are affine automorphisms with g_t g_u=g_(t+u), and t→g_t is faithful since for t≠0 its a_0-coefficient is nonzero. Their linear parts have the form I+N_t with every N_t N_u=0.

**Theorem.** Every rank-r proper subgroup L≤T fixes exactly p^{k(k−r)} points of V for 0≤r≤k−1. The full T fixes no point. Thus arbitrary subgroup rank k can be necessary even if *every* element and every proper subgroup has a fixed point.

Proof. For a basis t_1,...,t_r of L, fixedness requires the r linear equations f_x(t_i)=b(t_i) over F. The r×r evaluation matrix of the first r monomials t^(p^j), 0≤j<r, is invertible: a nonzero dependence would be a nonzero polynomial of degree at most p^(r−1) vanishing at every vector of the F_p-span of the t_i, hence at p^r points by additivity. So there are exactly |F|^(k−1−r) coefficient solutions, and all |F| values of y are free. If all t are fixed, the polynomial t^(p^(k−1))−f_x(t), nonzero and of degree p^(k−1), vanishes at p^k points, impossible. QED.

In particular rank k−1 has p^k fixed points for every hyperplane, disjoint for different hyperplanes since the sum of two distinct hyperplanes is T. Rank-one tests at k=2 pass for all nonzero group elements while the total action has no fixed point. The rank-k obstruction is not tied to one special choice of basis: it passes *all* proper subgroups.

## Smallest square-zero binary carrier at rank two

For p=2,k=2, F=F4, V=F4⊕F4 has binary dimension four. The action is (a,y)→(a,y+at−t²). For t≠0 each element fixes exactly the four points with a=t and arbitrary y. The three fixed sets are disjoint. This is minimal among binary affine actions of C2² with all linear parts I+N satisfying N_t N_u=0.

To prove minimality, suppose dimension≤3 and take the two generators (I+N_i,b_i). Each square-zero N_i has rank at most one, and elementwise fixedness means b_i∈im N_i. If either N_i=0 then b_i=0 and the simultaneous fixed set is the other's nonempty fixed set. If both have the same image, write N_i=vℓ_i. If the functionals differ, they are independent over F2, and equations ℓ_i(x)=scalar b_i are jointly solvable. If equal, the product is the translation b_1+b_2, which has a fixed point only if zero; then the original equations coincide. If the images are independent, write N_i=v_iℓ_i. The rank of N_1+N_2 is at most one (its square is zero), so ℓ_1=ℓ_2. Write b_i=c_i v_i. The product's linear part is I+N_1+N_2 and translation b_1+b_2 (as N_1 b_2=0); its fixedness implies c_1=c_2. Again there is a common solution. Thus dimension≤3 cannot have this obstruction.

## General lower dimension bound in the square-zero evaluation setup

More generally consider actions (x,y)→(x,y+A(t)x+b(t)), with t∈F_p^k and A,b linear in t. If every proper subgroup fixes but full T does not, the coefficient variable x must have at least k F_p-dimensions: the disjoint nonempty hyperplane solution sets require p^dim X≥(p^k−1)/(p−1)>p^(k−1). Also dim Y≥k. Indeed in Hom(T,Y) let E={t↦A(t)x}. Since −b∉E choose a linear separating functional ℓ annihilating E but not b. Write ℓ as a tensor in T⊗Y*. If its tensor rank were <k, its evaluation would depend only on restriction to a proper subspace L≤T, but −b|L agrees with an element of E|L, contradiction. Thus rank k, forcing dim Y≥k. Total carrier dimension at least 2k under this setup; our k=2 realizes it, and k≥3 admits the k² construction. The exact minimum at higher rank is not claimed.

## Graph consistency interpretation and archival joins

A bouquet of k loops with transition constraints given by a basis of these g_t has global consistent labels iff the actions have a common fixed point. Replacing loops by triangles sharing their root gives the same consistency problem on a simple graph (two identity transitions and one marked transition per triangle). Every proper holonomy subgroup has fixed labels but all transitions do not. Gaussian elimination on the full simultaneous system immediately detects the inconsistency: it is the test that considers only proper subgroup fixedness which fails.

- [Marked Frobenius trace-one descent](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/research/absolute-shtuka-marked-frobenius-return-trace-one-descent.md) handles a cyclic semilinear return with an integral trace-one averaging operator. Here there is a genuinely independent rank-k additive action, so a single return fixedness test cannot replace simultaneous descent. This is a finite local obstruction, not a defect in the cyclic theorem.
- [F16 nonsplit projective Frobenius descent](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/research/grassmann_F16_frobenius_stable_orbit_nonsplit_descent_20261214.md) distinguishes a Frobenius-stable orbit from a fixed representative, giving a concrete nonsplit extension. Our dimension-four affine witness similarly distinguishes individual from common representatives, on the same 16-point cardinality but not the same object.
- [Finite masked-core local survivor gluing](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/research/weil-erdos25-local-masked-core-survivor-gluing.md) uses exact compatibility of local masks. The proper-subgroup fixed-count formula supplies an explicit family where pairwise-looking gluing must be replaced by a full simultaneous test; no prime window follows.
- Peer [ordinary automorphism-engine dual affine decrement](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/research/automorphism-tower-recurrent-engine-dual-affine-character-decrement-port.md): named affine shear carries an erased character. The present nilpotent shear family has all products zero and controls the *joint* affine fixedness obstruction; it does not provide an ordinary Aut recurrence or halting encoding.

No absolute-shtuka, planar Jacobian, or global CSP theorem follows solely from this local affine construction.
