# Modulo-three four-point reads already recover every binary seam mask from 32 rows

For arbitrary covector assignments on F₂^n, n≥5, two binary additive-seam masks with identical named affine two-plane totals modulo three are equal. No common baseline, sparsity, or agreement of rows is required. This closes the unconditional binary case left open by the [odd-torsion and sparse recovery proof](https://github.com/eliottcassidy2000/math/blob/347b87865c460fde0e1410b21c803b4dc8326cc3/research/additive_seam_four_point_odd_modulus_and_sparse_recovery_20261213.md). It does not claim arbitrary binary graphs are recoverable, or decide the 16-row physical case.

## Plane parity constrains the possible potential

The exact mod-three kernel for arbitrary real-address weights reduced modulo three has the form
    A_xy−B_xy = f(x)+f(y)   in F₃.
Partition the addresses into P, N, Z where f is +1, −1, and 0. The pair toggles between binary masks iff the potential sum is nonzero. In a two-plane with a positive vertices, b negative vertices and c zero vertices, the number of toggled pairs has parity
    binom(a,2)+binom(b,2)+c(a+b).
It must be even because both masks have even plane totals as integers.

If three plane vertices are in Z, so is the fourth (one nonzero potential would toggle three pairs). Thus nonempty Z is an affine subspace, by closure under sums of three points. If two plane vertices are in Z and two outside it, the outside potentials have opposite signs: like signs would toggle five pairs, opposite signs four. If Z is proper and its direction contains two independent d,e, fix x outside Z and apply this fact to each of d,e,d+e using a pair in Z in the corresponding direction and its parallel pair starting at x. Moving by any of these three directions must flip the sign at x. But composing d and e preserves the sign. Hence either f vanishes identically, or Z has size at most two.

## Extend the two signs across the punctures

On a plane disjoint from Z, parity requires an even number of positive signs: an odd number gives a 3+1 split with three toggled pairs. Encode the two signs by one binary bit. Choose any affine hyperplane H containing Z (or any H if Z is empty). On the opposite half H' the bit is everywhere defined and has zero sum on each affine plane, so it is an affine function there. Let L be its linear part on the common tangent space. For distinct x,y in H−Z, choose x',y' in H' with x'+y'=x+y. The four points form a plane disjoint from Z. It forces the difference of the bits at x,y to be L(x+y). So the bit on H−Z has the same tangent linear part as on H', with possibly another constant. The two expressions extend to one affine bit on the whole space.

If the extended bit is constant, one of P,N has at least q−2 points. Otherwise each is a full half minus at most two points. In either case one has at least q/2−2 points. Inside P, A−B is −1 in F₃, so because A and B are binary values one mask is identically zero there. Inside N the roles reverse. Thus some binary seam would have a good (no bad-pair) clique of size at least q/2−2.

## The polar clique cap finishes the inverse

In dimension n the physical lift (x,L_x) lives in a nondegenerate split quadratic space of dimension 2n, with good pairs characterized by Q of the difference equal to one. A good clique of size 2n+3 would, after anchoring at one point, give 2n+2 vectors with polar Gram I+J (zero diagonal, off-diagonal one). This matrix is invertible in even size over F₂, impossible in dimension 2n. Yet q/2−2>2n+2 for n≥5. This contradiction forces f=0 and the two masks coincide.

Thus a trit per four-point read is enough for arbitrary binary seams at these sizes, despite failure on arbitrary binary graphs. The proof recovers the comparison mask, not a particular covector representative in its invisible gauge.
