# Exact recovery probability for random two-vertex charts

The [two-vertex invariant-factor result](euler_half_characteristic_two_vertex_full_krylov_divisor_20261212.md) gives the forced factor g=P/mu of all physical extensions, where mu is the minimal polynomial of the symplectic core S. It is not necessary to enumerate all charts. Let p run over irreducibles dividing mu, let d_p=deg p, and let b_p be the number of p-primary symplectic-core chains of maximal length (count both chains of each pair). From r independent two-vertex charts over the same fixed core, with independent uniform spoke columns, the probability that their gcd *together with P* is exactly g is
    product_(p|mu) (1 - beta_p^r),
    beta_p = q^(-d_p) + (1-q^(-d_p)) q^(-d_p b_p).
The new joining-edge can be fixed arbitrarily. No graph-size limit or unknown-core average is needed. This complements the earlier uniform-residual one-vertex law: the two-vertex residual factors are not a uniform monic sample, but their *first divisibility bits* are independent over the primaries.

## At a primary, the mixed response becomes a symplectic pairing

Use the even alternating pencil K of the gluing proof (bordered at odd order), with Pfaffian P. Dividing the sub-Pfaffian matrix by g gives C(z)=mu K(z)^(-1). At p evaluate it in F_(q^d_p), with alpha the image of z. It is alternating. At even order the single-deletion vector is Hc, so after reduction modulo p the two-vertex residual is
    (u+alpha c)^T C(alpha) (v+alpha c).
Here (z+a)P/g vanishes modulo p; the two offsets reproduce the single-spoke terms, and the constant self-pairing vanishes. At odd order the bordered pencil gives instead
    (u,1)^T C(alpha) (v,1).
In the constant hyperbolic-plane decomposition of that pencil, the border appends a fixed offset to each spoke covector on the symplectic core. Its core part is otherwise uniform, since restrictions of arbitrary old spoke covectors to c-perp are surjective. Thus in both parities we only need the rank and joint image of the residue pairings on the core.

After multiplying by the fixed symplectic matrix, the residue of mu (zI-S)^(-1) has rank b_p. In a Jordan decomposition over an algebraic closure, multiplication by mu cancels the largest pole at alpha, leaving the top-to-bottom rank-one map on each longest alpha chain and zero on the others. The effective alternating pairing on the quotient of the spoke space is therefore nondegenerate of dimension b_p over F_(q^d_p).

The linear map from F_q spokes onto the direct product of these residue spaces is surjective. For one p, its F_q-linear image spans the residue image and is stable under multiplication by alpha: applying the adjoint core operator before the residue map has that effect, by the resolvent identity (the difference is a multiple of mu). Hence the image is already the whole F_(q^d_p)-space. For several p, polynomial projectors in the adjoint core operator isolate each component by CRT, so surjectivity holds simultaneously. The fixed affine offsets do not change uniformity. Independent uniform spoke columns consequently give independent uniform vector pairs in every effective residue space.

The pairing vanishes with probability beta_p: a first vector of zero gives probability one, and any nonzero first vector gives a linear test with probability q^(-d_p). Thus the event p divides all r residual polynomials has probability beta_p^r. There are no other p to test if P is also included in the gcd. To obtain the formula *without* including P, a separate issue arises: accidental factors outside mu can divide all charts. Accordingly the displayed exact probability is for gcd(P, the r charts), or for no extra factor **among the known primary support**. The already available joining-edge toggle recovers P with one extra chart. This yields a physical full-recovery protocol even when the core is not visible.

For r>=2 the probability is bounded away from zero uniformly in the core size, because b_p>=2 and there are at most q^d irreducibles of degree d. In fact for each fixed r the failure probability is O_r(q^(1-r)) by summing beta_p^r over all primes. Uniformly for varying r>=2 a direct bound is (1+1/q)^r q^(1-r)/(1-q^(1-r)). The formula does not claim independence for higher primary valuation digits, which are not needed to decide equality with g.
