# Micro/macro tournament condensation on a fixed cyclic-triangle-free core

Cycle 55/223, 000040 (source protocol excluded; manifest title only). Combine the [exact core decoration cycle-index](https://github.com/eliottcassidy2000/math/commit/ea064baccb63d82c17291b9fdbecc800deb252fa), [twisted extraction](https://github.com/eliottcassidy2000/math/commit/b7f771712f886f92f901d948265d8f76faf92036), and [critical spine law](https://github.com/eliottcassidy2000/math/commit/400887ef81e23ba5abf06b2381aa6d3318fee27e).

Fix a finite nonempty triangle-module-free core C of h sites. Inflate its vertices by cyclically ordered ternary trees. Count total internal nodes K in the decoration (total tournament order h+2K). Write A(z) for ordinary internal-node tree series, D(z)=1/(1−z A(z²)) for self-converse, radius r≈0.3042184, R=sqrt(r), A(r)=a, square-root constant c from the preceding pass, d=sqrt(2)Rc. Then a_k=[z^k]A~c/(2sqrt(pi)) r^(−k)k^(−3/2), d_k=[z^k]D~1/(d sqrt(pi)) R^(−k)k^(−1/2).

## Ordinary fixed core
Let G=Aut(C), m_j(g) the cycle counts. Burnside counts decorations through |G|^(-1) Σ_g Π_j A(z^j)^m_j. For any g, only its singleton factors can be singular at r. Expanding them shows
number of C-decorations at K ~ (c/(2sqrt(pi)|G|)) r^(−K)K^(−3/2) Σ_g w_g,
where w_g=m_1(g) a^(m_1(g)−1) Π_(j>1) A(r^j)^m_j, and w_g=0 if m_1=0.

Uniformly sample a decorated isomorphism class, then uniformly sample one of its (labeled tuple, stabilizing core map) representations. Each class has exactly |G| such pairs. In the limit its witness g has probability proportional to w_g. Given g with w_g>0, one uniformly chosen fixed site carries a giant decoration with K−O_p(1) internal nodes. Every other cycle j carries an independent critical Boltzmann tree with probability r^(j·size)/A(r^j) per actual tree. Proof for a prescribed finite choice of all other trees: the remaining singleton coefficient a_(K−s)/a_K→r^s; the sum of the resulting limiting probabilities over all finite choices and fixed sites is exactly one by the displayed constant. Distinct giant sites are disjoint for K large. This gives tightness and discrete convergence even though a critical singleton's limiting size has infinite mean.

The phrase K−O_p(1) concerns internal-node mass (leaf mass likewise h+2K−O_p(1)). It is a canonical macro/micro phenomenon, not just average size.

## Even self-converse core
If C is not self-converse, no such inflated tournament is self-converse, by uniqueness of pruning. If it is, let A_C be the anti-map coset. Every anti-map has only even cycles of lengths 2 mod4. Decorations on an anti-orbit are paired converses, so K is even; write K=2J. The generating function is |G|^(-1) Σ_(α∈A_C) Π_(j even) A(z^(j/2))^m_j(α). At z=r the same argument applies to factors from 2-cycles. At least one anti involution exists (odd power eliminates the odd-order square), so the nonzero limiting amplitude is
w^even_α=m_2(α) a^(m_2(α)−1) Π_(j>2) A(r^(j/2))^m_j.
The count grows as c r^(−J)J^(−3/2) Σw^even/(2sqrt(pi)|G|). A uniformly chosen self-converse decoration with a uniform anti-map witness has one giant exchanged pair, each of size J−O_p(1), and tight other decorations with independent Boltzmann weights r^(j size/2).

## Odd self-converse core
Every anti-map has exactly one singleton; thus generating function is
D(z) |G|^(-1) Σ_(α∈A_C) Π_(j even) A(z^j)^m_j.
All paired factors are finite at R (the 2-cycle factors have a bounded square-root branch). Their positive values multiply the inverse-square-root singularity of D. The count at K grows as R^(−K)K^(−1/2)/(d sqrt(pi)|G|) times Σ_(α∈A_C) w^odd_α, where w^odd_α=Π_even A(R^j)^m_j.
In this case ALL anti-map types contribute, even those without a 2-cycle. Their limiting witness law is proportional to w^odd. The unique invariant core site carries a giant self-converse decoration of K−O_p(1), all others independently tight with tree weights R^(j size)/A(R^j). Exactly the same fixed-choice coefficient ratio now uses d_(K−s)/d_K→R^s. Consequently its fixed-spine length divided by sqrt(K) has the same Rayleigh survival exp(−d² x²/4) as the standalone tree.

All three statements follow from [singularity transfer](https://epubs.siam.org/doi/10.1137/0403019) and normalization of the limiting Boltzmann probabilities. In odd converse case the other boundary point −R contributes only lower order.

## Archive joins
- [Session211 micro/macro synthesis](https://github.com/eliottcassidy2000/math/commit/f9de668e6caaec77b829c13e3d87cf1ad8db61a3): distinguish local path-cover data and global structure. Here one local block carries nearly the whole global size.
- [Ternary receiver core parity vs nonlinear restrictions](https://github.com/eliottcassidy2000/math/commit/2e5b25de19a89944e917b7ba6231ef0093fcb4c5): odd/even rails legitimately separate before applying the same series.
- [Two-pole Laurent bank and first composition singularity](https://github.com/eliottcassidy2000/math/commit/0a16b76ca065dd572889489efd3a2bbff7eeb519): actual shared singularity can control a named composition rather than an aggregate radius.
The fixed core assumption is essential; a uniform tournament at growing order is generally a large core rather than a giant decoration of a fixed core. No claim about full A000568 asymptotic beyond the separate Burnside result, Collatz, or Chan–Pak.