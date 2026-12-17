# The exact split-prime window in the original ERH assembly

Put n = [L:Q] for a finite Galois extension of Q and let Q_L be the rational primes unramified and completely split in L. For each fixed 0 < A < B,
 
    sum_{x^A <= p <= x^B, p in Q_L} 1/p  ->  log(B/A)/n.

This is a source-local replacement for the broad reciprocal-window argument, not a new prime distribution theorem. It uses the residue identity already present upstream, not effective Chebotarev or a zero-free region. In particular any B>A works for the existential positive mass field; for the proof's stronger witness c=1, all B>A exp(n) work and all A<B<A exp(n) fail. The critical ratio for unit mass as a **limit** is exp(n); this proof does not determine which side of 1 the finite windows lie on at equality.

## The source edge

- Original release mirror pinned at [97456339](https://github.com/Deicyde/alpoge-dec14/tree/97456339ecfa53d170bb67810b5134415d4f9598); [MIT verification](https://math.mit.edu/~drew/alpoge-anon-claude/index.html).
- [M29208, w812585](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M29208.lean#L22-L25) asks for `forall A>0, exists B,c>0` and an eventual window bound. The result above permits B=(1+eta)A and c=log(1+eta)/(2n) for every eta>0.
- [M18924, w924064](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M18924.lean#L23-L46) chooses c=1 by bounding two tails using a second series. The [reading edition guide](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/ERH.md#the-input-about-primes) follows that route.
- [M77887, w225785](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M77887.lean#L106-L182) states bounded error. In its **proof**, retain the three terms on the right of the identity `w036682` rather than estimating their absolute values. The residue theorem, continuity of h at 1 and the finite ramified sum give an actual limit.

Specifically, with Phi(eps)=sum_{p in Q_L} p^(-1-eps), that identity gives

    n Phi(eps) = log(1/eps) + C_L + o(1),
    C_L = log |res_{s=1} zeta_L(s)| - Re h(1) - sum_{p ramified} N_p/p.

Here h is the holomorphic correction in the prime-norm exponential expansion, and N_p is the number of prime ideals of norm p. The residue is nonzero, so the real logarithm is continuous at its absolute value. The finite correction is continuous at eps=0. The source checks this correction before bounding it.

## From the residue to a hard window

Write y=log x and put mass p^(-1) at t=log(p)/y. The resulting measure mu_y has infinite total mass, so first multiply by w(t)=exp(-t)(1-exp(-t)), then push forward to u=exp(-t) on [0,1]. The finite measure nu_y has j-th moment, j>=0,

    int u^j d nu_y = Phi((j+1)/y) - Phi((j+2)/y)
                   -> log((j+2)/(j+1))/n.

Those are exactly the moments of the pushforward of w(t) dt/(n t): integrate exp(-(j+1)t)-exp(-(j+2)t) against dt/t, or integrate int_{j+1}^{j+2} exp(-st) ds first and interchange the two positive integrals. The zeroth moment bounds the total masses, so polynomial approximation makes the measures converge weakly on the compact interval. The limiting measure has no atoms at exp(-A), exp(-B). The multiplier 1/[u(1-u)] is bounded and continuous on that subinterval, so apply weak convergence to the interval indicator times this multiplier, approximating at the two endpoints. After undoing the weight the limit is int_A^B dt/(nt), as claimed. The same proof gives convergence against bounded, compactly supported Riemann-integrable tests away from t=0, with the endpoint-null condition implicit in that formulation.

## Two limits of the transfer

1. Bounded error in `w225785` alone need not give the exact limit abstractly. In the coordinate T=log p, take positive model density (1+eta cos(omega log T)) dT/(n T) on T>=1, with 0<eta<1 and omega>0. The oscillatory Laplace term is bounded uniformly as eps tends to zero by integrating by parts against the monotone factor exp(-eps T), using a bounded primitive in log T. But the hard window [Ay,By] has a persistent oscillation unless omega log(B/A) is a multiple of 2pi.
2. The actual asymptotic with a finite constant does not by itself settle the unit threshold at equality. The positive model densities (1 +/- (2+T)^(-1)) dT/(nT) have the same leading logarithm and finite constants in their Laplace transforms (the perturbations are integrable) but lie on opposite sides of 1 on every sufficiently late critical window. Their constants can be made identical by adjusting positive finite mass in a fixed bounded interval. These are measure models, not claims about the sign of the arithmetic remainder.

The proof uses the same distinction as marked residue moment readouts: finite individual tests need not reveal the interval, while a full moment family on a compact coordinate determines the limiting measure. No fresh Lean compilation, undocumented absolute-shtuka transport or strengthened zero-free conclusion is asserted.
