# Mod-three affine plane totals determine every binary covector seam

Let V=F₂^n with n≥4. On named rows, a binary seam mask has values (L_x+L_y)(x+y) on unordered distinct pairs. Adding the constant-one convention for bad edges makes no difference to the result. **The totals on all named affine two-planes, read modulo 3, determine the mask without any sparsity or agreement hypothesis.** No direct edge reads are needed. The covector array itself still has its invisible gauge.

[Lagrange's mod-three kernel theorem](https://github.com/eliottcassidy2000/math/blob/347b87865c460fde0e1410b21c803b4dc8326cc3/research/additive_seam_four_point_odd_modulus_and_sparse_recovery_20261213.md) shows that equality of the plane totals means the difference of the two integer masks, reduced modulo 3, is f(x)+f(y) for a potential f:V→F₃. Arbitrary binary graphs can have this ambiguity (the empty graph and a full star are an example). We show no nonzero such potential is compatible with two physical covector masks.

## 1. Parity and rank force an affine zero set

Let A,B,C be the sets where f is 0,1,−1 respectively. Let D be the XOR of the two binary masks. Because integer differences are in {−1,0,1}, D is exactly the support of f(x)+f(y). Thus D is zero within A and between B and C; it is one from A to its complement and on every pair inside either B or C. Also D is a physical seam: use the sum of the two covector arrays over F₂.

The D-matrix, with zero diagonal, has binary rank at most 2n+2. Indeed for its covectors T_x,

    D_xy = T_x(x)+T_y(y)+T_x(y)+T_y(x),

a sum of two rank-one terms and two matrices of rank at most n. On B∪C it is block diagonal with two off-diagonal all-one blocks. Each block of size b has rank at least b−1 (including the harmless empty case). Therefore |B|+|C|≤2n+4. Since n≥4, |A|≥2^n−2n−4≥4.

On every affine plane, the parity of the six D-labels is zero: each row covector is evaluated against the sum of the three nonzero directions of that plane, which is zero. No plane can consequently contain exactly three points of A; such a plane would have precisely three nonzero labels. Therefore A is closed under ternary sums. After translating a point of A to zero, A is a linear subspace W. If W=V, we are done; suppose W is proper.

## 2. Cross labels determine the missing gauge

Subtract the common covector T_0 from all rows, preserving all D-labels. For y∈W, T_y(y)=0 by the zero edge to 0. Moreover T_y(z)=T_z(y) on W. Pick a basis of W among its row addresses: these evaluations show that the restrictions T_y|_W come from one alternating bilinear form on W. Extend that form to V and subtract its row covectors, again preserving D. Thus all T_y for y∈W now vanish on W, but may still have transverse components.

For any x outside W, the unit edge to 0 gives T_x(x)=1. The unit edges from x to every y∈W then imply T_y(x)=T_x(y). The outside points span V: a fixed x₀ outside W and x₀+w are outside for each w∈W, so their differences span W as well. Evaluate T_y on a basis chosen from outside points. All evaluations are linear in y by the displayed relation, so y↦T_y is a linear map from W to its annihilator. This map is the cross block of an alternating form on V: choose a complement of W, set the form to zero on each diagonal block, and use transposed cross blocks. Subtract it. Now T_y=0 for every y∈W.

The unit edges from x outside W to 0 and to every y∈W now force T_x(y)=0. Hence two points outside W in the same coset of W have D_xy=0, since their difference lies in W and both covectors kill W. But such a coset has |W|≥4 points, colored only B or C, so two of them have the same color and require D_xy=1. Contradiction.

This proves F₃ plane readout injectivity **on the physical binary seam masks**, even though its linear kernel on arbitrary real or mod-three edge weights is nontrivial after reduction. It does not assert that four-point mod-three totals recover ternary-address zero masks, and does not turn the exact grouped observer into a fast decoding algorithm.

## Archive draws

- [Global rank-six cochain support](https://github.com/eliottcassidy2000/math/commit/803e35601517d6cc9b07f0025ff02a04d112e695) separates the rank of a global witness from its apparent local support. Here two clique blocks consume rank together and force a sizeable zero set.
- [Collatz forcing cocycle](https://github.com/eliottcassidy2000/math/commit/8ab6b3e3582f4b311c14c48d1a8e79d5635aa6c3) separates a change of representative from a changed orbit readout. Here the two invisible alternating gauges must be justified separately before the coset obstruction works.
- [Self-complementary tournament census](https://github.com/eliottcassidy2000/math/commit/9e60bb9dddab4afe3f7dd611b6187c736fbbc308) uses a quotient by a genuine symmetry. The mod-three kernel here is a linear observer ambiguity, not an equivalence of physical seams: the parity and gauge constraints remove it.
