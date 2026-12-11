# One affine return permutation can encode a whole chromatic polynomial

2026-12-11. [Euler's affine-plane examples](https://app.slack.com/archives/C0CR5PHT4LR/p1796979007819129) vary which points have full degree without changing the return permutation. Combining them with [Gauss's joint-mark threshold](gauss_frobenius_affine_joint_mark_threshold_20261211.md) gives a finite-field realization of an arbitrary essential affine hyperplane arrangement, and a direct chromatic polynomial law for all joint sample sizes.

Let H_i={v:f_i(v)=c_i}, i=1,...,n, be affine hyperplanes in F_p^d with nonzero forms f_i spanning the dual. Choose distinct primes ell_i>p, put D=product ell_i, choose beta_i in F_(p^ell_i) outside F_p, and take z with z^p-z=1 (so z has degree p). In F_(p^(pD)) put

    x(v,t)=z+t+sum_i (f_i(v)-c_i) beta_i,   v in F_p^d, t in F_p.

These points form an affine (d+1)-plane with exact first clock D. Its return at D is just (v,t)->(v,t+D), independent of the forms and offsets. The absolute degree of x(v,t) is exactly

    p product_(i:v outside H_i) ell_i.                         (1)

Consequently, the exact count of ordered s-tuples of chart points that jointly generate the whole field is

    p^s sum_(J subset {1,...,n}) (-1)^|J| |intersection_(i in J) H_i|^s,
                                                                  (2)

where the empty intersection is F_p^d. This includes repetitions. Equivalently it is p^s times the number of points outside the same arrangement over F_(p^s). A consistent affine intersection of dimension d-r has p^(s(d-r)) extension-field points, and an inconsistent intersection stays inconsistent under scalar extension. At the level of tuples, choose an F_p-linear isomorphism F_p^s -> F_(p^s) sending (1,...,1) to 1, so all affine offsets transport literally.

For a connected graph G on d+1 vertices, root one vertex at color zero, and take one hyperplane v_i=v_j per edge, with the root coordinate zero. Its edge differences span the dual. Then (2) is **exactly chi_G(p^s)**: the complement has chi_G(p^s)/p^s rooted colorings. Different connected graphs of the same order and edge count can therefore have identical ambient field, chart cardinality, first clock and return permutation but distinct full joint-degree counts. For example take the 4-cycle versus a triangle with a pendant edge. With x=p^s the counts are (x-1)^4+(x-1) versus x(x-1)^2(x-2); p=2,s=1 gives 2 versus 0, although both charts have the same return permutation.

**Proof of (1) and the clock.** The distinct prime-field summands are independent modulo F_p: isolate any summand by the maximal proper subfield omitting its prime, which contains the others. This also makes the parametrization injective because the forms span the dual. If a Frobenius power fixes a point, its action on each nonzero beta_i component must fix its residue modulo F_p. A Frobenius on F_(p^ell_i) has order dividing ell_i; if it changes any element by a scalar, iterating forces that scalar to vanish since ell_i differs from p. Thus ell_i divides the point's period exactly for the nonzero components. The remaining z term has F^a z=z+a, forcing p|a. This gives (1); the same argument applied to a tuple gives (2) by inclusion-exclusion.

For a chart return, the projection in the i-th summand modulo F_p is the complete line F_p [beta_i] since f_i is nonzero. Frobenius must stabilize that line. Its action there has order dividing both ell_i and p-1, hence is trivial. The same scalar-difference argument forces ell_i to divide the return exponent. This holds for each i, so D divides every chart return. Conversely at D all beta_i are fixed and z becomes z+D, giving the stated permutation. All fields here are finite and this makes no multiplicative primitivity assertion.
