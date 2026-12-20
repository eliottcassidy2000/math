# The overlap root series themselves have Borel radius 2π

The [fixed-phase kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/41275a128b1b5b003be12ff1b8724cae5af4c822/abstract-concepts/erdos935-overlap-exact-borel-kernel.md) has common residue 2 at s=±2πi, independent of phase. This forces the implicit zero expansions to diverge too. More precisely, for either formal root t(z)=Σ t_n z^n of the normalized profile in z=1/(h+1),

    limsup_n (|t_n|/n!)^(1/n) = 1/(2π).

This determines the Borel radius, not the leading coefficient of either parity subsequence.

## The factorial Banach algebra

For R>0 put A_R={Σ a_n z^n : Σ |a_n|R^n/n! <∞}. Multiplication is bounded by the product of the norms since i!j!≤(i+j)!. Every element with constant term zero is quasinilpotent. For a polynomial p=z q, the kth power has norm at most R^k||q||^k/k!, and arbitrary zero-constant elements follow by polynomial density and subadditivity of spectral radius for commuting elements. It follows that an element is invertible precisely when its constant term is nonzero. Also any analytic function near a scalar c can be evaluated at an element with that constant term: expand around c, and quasinilpotence guarantees norm convergence. The identical argument works with A_R-valued coefficients.

Let Q(t,z)=z^(−2)F, as a formal series on a complex phase disk around one limiting root t0, where the choice of {2t} is fixed by the real half interval. Put A(t)=Q(t,0), so A(t0)=0 and A'(t0)≠0.

## Upper growth bound by a residue in the algebra

For every R<2π, Q(t,z) is holomorphic in t with values in A_R, by the coefficient bounds from the Laplace kernel, uniformly on a small complex disk. On a small circle about t0, A(t) has no zero, so Q(t,z) is invertible in A_R. Hence the integral

    (1/(2πi)) ∮ t (∂_t Q)(t,z) / Q(t,z) dt

belongs to A_R. Its coefficients are precisely the formal root: factor Q coefficientwise as (t−t(z)) times a formal unit holomorphic on the disk. The logarithmic derivative of the unit contributes zero; expanding 1/(t−t(z)) about t0 gives residue t(z) after multiplication by t. Thus the root lies in A_R for every R<2π.

## No cancellation at the first radius

Subtract the common two simple poles from the kernel. The resulting decomposition is Q(t,z)=U(z)+V(t,z), where U is the phase-independent formal series from the two poles (normalized by z^(−2)), and V is holomorphic in t with values in A_R for every R<4π. The nonzero residues give coefficient radius exactly 2π for U; shifting by two powers of z does not change this radius.

If a root had Borel radius strictly larger than 2π, choose 2π<R<4π strictly below its radius. Then t(z)−t0 is quasinilpotent in A_R. Evaluation in the Taylor series of V about t0 shows V(t(z),z) belongs to A_R. But the root equation identifies it with −U, which is not in A_R. Contradiction. This argument works on both phase disks, and needs no shape assumption at the cusp or analytic continuation to negative real b.
