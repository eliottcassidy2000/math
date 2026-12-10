# Erdős #25: remove dense tails by activated coarse covers

**PROVED, sufficient criterion.** Suppose a singleton residue system has subsystems \(S_j\) to which the [vertical unit-boundary criterion](erdos25_vertical_unit_boundary_erdos_20261210.md) applies. Suppose the rules omitted from \(S_j\) can be covered by countably many **coarser residue classes**, each via divisibility of its modulus, with total reciprocal modulus cost tending to zero. Then the original system has logarithmic density equal to its profinite union measure, uniformly over all common unit rotations. It may have positive vertical boundary, and the sum of its own reciprocal moduli may diverge.

## The activated covering bound

A rule \((m,a)\) permits the residue \(a\bmod m\) starting at \(n\ge m\). A coarse class \((d,b)\) covers it if \(d\mid m\) and \(a\equiv b\bmod d\). After any common unit rotation \(U\) the divisibility refinement still holds: the rotated fine class reduces to the rotated coarse one. Moreover a hit \(n\ge m\ge d\) in the fine class is counted by the *activated* coarse class, starting at \(d\).

For any residue modulo \(d\), the \(i\)-th positive member at or after \(d\) is at least \(id\). Therefore its harmonic count through \(X\), divided by \(H_X\), is at most \(1/d\), independently of the rotation and \(X\). A tail covered by classes \((d_\nu,b_\nu)\) contributes at most \(\sum_\nu1/d_\nu\), by the union bound; its profinite measure satisfies the same bound. This proves the criterion by applying the vertical-boundary theorem to \(S_j\) with \(j\) fixed, then letting the tail cost go to zero. The same argument works with weighted fractional covers: it suffices that the weights of the coarse ancestors of each omitted rule sum to at least one, and then the cost is \(\sum_\nu w_\nu/d_\nu\).

The activation clause matters. Without it, covering by a residue at a huge modulus can still count a tiny positive representative before the modulus; the uniform \(1/d\) harmonic estimate would not follow.

## A system with divergent reciprocal mass and positive vertical boundary

Choose disjoint sparse prime sets \(\{p_j\}\), \(\{r_j\}\), each with reciprocal sum below \(1/4\). From the remaining primes choose disjoint **finite** blocks \(B_j\), with \(\sum_{q\in B_j}1/q\ge p_j\); this uses divergence of the sum of prime reciprocals on the complement. For each \(q\in B_j\) use one rule modulo \(p_jq\), defined by \(n\equiv0\bmod p_j\) and \(n\equiv1\bmod q\). Also use \(n\equiv1\bmod r_j\) at each \(r_j\). All moduli are distinct.

The original reciprocal sum diverges: the rules in each block alone have total cost at least one. But retain only the first \(J\) finite blocks and first \(J\) sparse rules. Their complement is covered by the single gate \((p_j,0)\) per discarded block and the sparse classes \((r_j,1)\), giving cost \(\sum_{j>J}(1/p_j+1/r_j)\to0\). Thus the system has uniform logarithmic convergence.

On the positive-probability valuation event \(W_{p_j}=0\) for all \(j\), none of the block rules is available. Almost surely all but finitely many \(r_j\) have \(W_{r_j}=0\), by the summability assumption. The remaining unit cylinders are dense in the unit group, since any finite quotient misses a fresh compatible \(r_j\). Their complement has positive Haar measure: its conditional measure is the product of \(1-1/(r_j-1)\) over the compatible primes. Hence the vertical boundary on this event has positive measure. The coarse test works here precisely because it measures cost **before** closing fibers, not because those closures become harmless.

**Boundary.** This supplies an explicit sufficient tail condition, not a characterization of negligible tails. If no inexpensive residue ancestors exist, a small profinite union measure alone does not give the proved uniform finite-cutoff estimate.
