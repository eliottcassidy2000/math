# Injective arcs force a half-primorial bound as soon as the tower exceeds n

The [period-two analysis](https://github.com/eliottcassidy2000/math/blob/bde64a08311c059756269c8c41bea058a6ef014b/research/gilbreath-power-four-period-two-and-farey-tower-obstructions.md) classified arcs below 5/21 by explicit signed patterns. The [adjacent-run staircase](https://github.com/eliottcassidy2000/math/blob/764135f6648c133f29f672157f4b7abfbadb34b9/research/gilbreath-power-four-adjacent-run-entropy-sharper-staircase.md) then used entropy plus Farey counting. Here no list of itineraries or bound on their entropy is needed below span 1/4: a short arc makes the backward orbit rigid. This improves all the lower bounds below one-half in the superlinear-height regime.

**Theorem.** For n-entry four-phase rails with common center and common start and with amplitudes (1,4,\ldots,4^{k-1}), put (Q=4^{k-1}). If (Q/n\to\infty), then
[
\liminf_{n\to\infty} \frac{\log g_{\min}(n,k)}n\ \ge\ \frac12.
]
For any fixed (t<1/2), every sufficiently large odd prime (p≤tn) must divide the center. The statement does not give an upper bound in this growth regime, nor does it realize simultaneous prime runs.

## The finite rigidity lemma

Let (T(x)=4x+1/2\pmod1). Suppose (x_0,\ldots,x_N) is an orbit segment of T contained with zero in an arc of length at most a fixed (\delta<1/4). Lift the arc to an interval I=[−a,b] on the line. Put (eta=1-4\delta>0). If two points y,y' in I (written in this lift) have |y−y'|<η and their respective predecessors z,z' lie in I, then
[
4(z-z')-(y-y')\in\mathbb Z,\qquad
|4(z-z')-(y-y')|<4\delta+\eta=1.
]
Hence (z-z'=(y-y')/4). The same inequality can be applied repeatedly going backwards because the difference shrinks at every step.

Choose a fixed integer C so that the last C+1 positions contain two within distance strictly less than η, by partitioning any interval of length δ into C bins of length <η. For example C=1+ceil(δ/η) suffices. Let those positions have indices i<j, with (N-C≤i<j≤N), and put d=j−i≤C. Going i steps backwards gives
[
x_d-x_0=4^{-i}(x_j-x_i).
]
But (T^d(x)=4^d x+(4^d-1)/6\pmod1), so
[
x_d-x_0=(4^d-1)x_0+(4^d-1)/6-m
]
for an integer m. Therefore (x_0) is within (O_\delta(4^{-N})) of
[
\frac{m}{4^d-1}-\frac16,
]
a rational of bounded denominator depending only on δ. This conclusion is uniform over all allowed positions of the arc. In particular the set of initial phases is confined to O_δ(1) rational-centered windows of width O_δ(4^(-N)), with rational centers chosen from one finite set independent of N. The specific orbit need not be periodic.

## The prime grid

At a unit center mod p, the [four-phase wheel reduction](https://github.com/eliottcassidy2000/math/blob/6e264a5a403605a1ed18aea0723d7162b973da7b/research/gilbreath-four-phase-common-start-amplitude-circle-exponent.md) requires (x_j=1/2+4^j u\pmod1), with u a nonzero p-grid phase, to fit in an arc of length at most (3/4-n/(4p)+O(1/p)). The common small shift between the continuum and the finite phases changes this by only O(1/p), independently of k. Fix t<1/2; for p≤tn and p sufficiently large this permits an arc shorter than one fixed δ<1/4, or else forbids the unit center immediately.

Apply the lemma with N=k−1. The grid phase u is O_δ(1/Q) from a rational with denominator bounded solely by t. A nonzero grid phase of prime denominator p larger than this bound is different from each of these rational centers and has distance at least (1/(B p)) from them, where B is the bound on denominators. Since Q/n→∞, the required approximation is impossible uniformly in p≤tn. All these primes must divide g, and the prime number theorem, followed by (t\uparrow1/2), proves the lower bound. Neighboring multiples of four give the same statement for any n.

The threshold here is an injectivity radius (1/4), not an assumption that the branch never wraps: the integer carry between two close compatible predecessors has to be zero. This strengthens the intermediate Farey estimates near height n. The [superlinear bound for very many rails](https://github.com/eliottcassidy2000/math/blob/441b50030b493aeeb6474004a2ab2a900cd570fc/research/gilbreath-power-four-very-many-rails-superlinear-lower-bound.md) uses a different mechanism once orbital sums can see the full wheel.
