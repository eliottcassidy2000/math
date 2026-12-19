# Five marginal resets can have an arbitrarily large positivity surcharge

The [phase-reset problem](https://github.com/eliottcassidy2000/math/blob/543b1e948cb8e9aee989ccd1efacb4e7699df8b9/research/marked-tower-two-modulus-optimal-phase-reset.md#five-simultaneous-marginals-positivity-can-cost-an-extra-interval) reduces the shortest nonnegative sampling span to one plus the minimum degree of a coefficientwise nonnegative multiple of a root polynomial C. The example on moduli 6,10,14,15,21 pays one unit over simple root counting. The *same five-edge shape* gives an arbitrarily large surcharge.

Take four distinct primes p<q,r,s and moduli pq, pr, ps, qr, qs (the edge graph is K₄ minus the edge rs). The exact positivity surcharge above the root-count span is **p−1**. It grows without bound, even though both the graph and number of marginals are unchanged.

## The lower bound: the initial coefficients cannot turn positive early

More generally put a distinct prime at each vertex of a simple graph with no isolated vertices, and use product moduli on its edges. The required polynomial is

    C(z) = ∏_(vertices v) Φ_(p_v)(z) · ∏_(edges uv) Φ_(p_u p_v)(z).

If d=|E|−|V|>0 and p is the smallest prime, then C(z)≡(1−z)^d mod z^p. This uses Φ_l=(1−z^l)/(1−z) at prime l, and Φ_lm=(1−z^lm)(1−z)/[(1−z^l)(1−z^m)] for distinct primes. Suppose H=CQ is nonzero and coefficientwise nonnegative, and remove any initial power of z. If deg Q+d<p, the entire polynomial (1−z)^d Q occurs verbatim as the corresponding initial coefficient block of H. It would be nonnegative and nonzero, yet evaluates to zero at 1. Impossible. Consequently deg Q≥p−d; for the five-edge graph d=1, giving p−1.

## The matching upper bound: assign every edge one endpoint factor

Multiply once by Φ_p. Use the two copies of Φ_p on edges pq and pr, the copy of Φ_q on qs, the copy of Φ_r on qr, and the copy of Φ_s on ps. Every pair factor is now of the form

    Φ_l(z) Φ_lm(z) = 1+z^m+…+z^((l−1)m),

which is explicitly nonnegative. Therefore the positive multiple has degree exactly deg C+p−1. Put its normalized coefficients on integer phases and add an independent uniform phase on [0,1], exactly as in the original phase-reset lemma. This achieves the span, with no requirement of resetting the joint residue.

For example assign p,q,r,s=5,7,11,13. The marginal moduli are 35,55,65,77,91. The root-only span is 277; the optimum nonnegative span is **281**, while the joint modulus is 5005.

At degree p−1 the correction is unique up to scale: the low coefficients of (1−z)Q force the coefficients of Q to be nondecreasing. Reversing the full polynomial preserves coefficientwise nonnegativity and C is reciprocal, so the reversed Q is also nondecreasing. Thus all coefficients are equal. This proves uniqueness for every excess-one example attaining the lower bound, not just the specific placement of the smallest prime.

The same assignment argument gives an upper bound for any such graph: assign each edge to one endpoint; a vertex assigned a_v edges needs max(a_v−1,0) extra prime factors, and costs (p_v−1)max(a_v−1,0) degrees. Any unused prime factor is itself nonnegative. In particular connected pseudoforests need no extra factor (assign injectively to endpoints), while a connected excess-one graph has the exact surcharge p−1 whenever the smallest-prime vertex can absorb the one extra assignment. The lower bound is an algebraic obstruction on *all* sampling weights, not just this factor construction.
