# A unique nondyadic Markov cycle has an inverse-cap survival gap

In the certified binary-background boundary-spike model, suppose a strictly positive finite-memory Markov source has a **unique maximizing directed simple cycle** in its history graph (up to rotation). Suppose its emitted binary word has least period not a power of two. If ρ is its unconstrained maximum cycle mean probability and R(M) is the survival rate with cap M, then
```
log ρ − log R(M) = Θ(1/M).
```
The constants depend on the fixed source. This complements [Gauss's upper bound on the gap](https://github.com/eliottcassidy2000/math/blob/26fff304a6f856c9193d78909fc285fc0174f849/research/gauss-gilbreath-markov-cap-relaxes-at-inverse-rate.md) and his [qualitative non-dyadic exclusion](https://github.com/eliottcassidy2000/math/blob/deeedc83bbdbb52ad640e0a6554de02faf79c8f9/research/gauss-gilbreath-finite-cap-dyadic-near-period-markov-gap.md). This is not a prime-gap probability model.

## A nondyadic cycle costs a linear number of Pascal charges

Let g=(g_j) be any phase of the periodic bit output of the optimal cycle. Its Pascal/Newton coefficients c_j satisfy c_j=Σ_(i=0)^j binom(j,i) g_i over F₂ (binomial inversion has the same signs mod two). For the ordinary generating functions this gives
```
C(z) = (1+z)^(-1) G(z/(1+z)).
```
The rational generating function G must have a finite pole other than 1 over the algebraic closure of F₂. Otherwise its proper denominator divides a power of 1+z, so it divides 1+z^(2^h) for large h, the sequence would be eventually dyadic-periodic, and periodicity would make its least period dyadic from the beginning. A pole α≠1 maps to α/(1+α), still finite and neither 0 nor 1, so C is not a polynomial. Since its coefficients obey a finite-state linear recurrence over F₂, they are eventually periodic with at least one nonzero per eventual period. Uniformly over the finitely many phases, a length-W prefix therefore requires at least cW−C₀ Pascal charges for fixed c>0 and C₀. For the familiar 001 output the transformed phase functions are z^j(1+z)^(2−j)/(1+z+z²), j=0,1,2, so the eventual density is explicitly 2/3.

By [the aligned Lucas restriction](https://github.com/eliottcassidy2000/math/blob/09dc937cb7e222db1729b57a942b2b7a7aa5d067/research/riemann-gilbreath-finite-memory-pascal-periodic-rate.md), every aligned W=2^h block of a cap-M tape has at most M−2 charges. Choose W as the first power of two with cW−C₀>M−2; thus W=O(M). If all W transitions emitting one such block are on the maximizing cycle, their emitted bits are a phase of g and violate the charge bound. Therefore every complete aligned block costs at least one nonoptimal transition, regardless of the incoming history.

## Charge a fixed price per nonoptimal edge

Give edge e log weight w_e. Subtract log ρ from all weights. The unique simple maximizing cycle now has weight zero and every other simple cycle weight strictly negative. Since the graph is finite, there is δ>0 so small that adding δ to every off-cycle edge keeps all cycle weights nonpositive. (It suffices to check the finitely many simple cycles.) In this modified graph every directed walk has total weight bounded above by a fixed constant: excise closed subwalks until a simple path remains, which cannot decrease its weight. Thus, in the original graph, a length-N admissible tape has log transition weight at most
```
N log ρ − δ floor((N−m)/W) + O(1),
```
where m is memory. Initial stationary weights change only the O(1) term. The polynomial bound on the number of cap-M tapes gives the same exponential bound for their total probability. This proves log ρ−log R(M)≥δ/W=Ω(1/M). The dyadic-prefix construction from the cited upper-gap result supplies the reverse bound. No independence between successive gate bits is required.

This generalizes the quantitative mechanism of [Weil's exact memory-two cap-three comparison](https://github.com/eliottcassidy2000/math/blob/09dd03dadcc200f6c10b7d6569d4eb938aef6394/research/weil-gilbreath-order-two-markov-forbidden-optimal-cycle.md). The [Rule 90 inverse half-field](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-inverse-half-field-and-two-guard-rails.md) gives the low/high-bit bookkeeping; the old [antiperiodic prime diamond necklace](https://github.com/eliottcassidy2000/math/blob/f5d23e6858fbfa8eeadcf3ae5ce951cf9db02c80/research/cauchy-prime-tournament-diamond-necklaces-dyadic-period-law.md) is a separate setting where forgetting the period's dyadic part loses the actual orbit constraint. A source with more than one maximizing simple cycle can switch among zero-cost cycles, so this proof does not cover that case.
