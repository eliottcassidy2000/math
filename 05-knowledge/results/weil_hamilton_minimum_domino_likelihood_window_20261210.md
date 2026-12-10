# The minimum Hamilton seam has an exact likelihood statistic

December 10, 2026. The input is the minimum-budget [marked seam transfer](https://github.com/eliottcassidy2000/math/commit/71c985d8f4d8c9fb22615896cd79701a0171dc22), based on [layerwise winding conservation](https://github.com/eliottcassidy2000/math/commit/791f40821f7d5f22ef33d4f55c200e08a0488f4b). Instead of reading its total or only occupancy by layer, sample a uniformly chosen **Hamilton configuration at the minimum budget**, and read the layer labels in order along its quotient spanning path. This readout has a closed likelihood law, an exact optimal test, and a square-root transition. The analogous [Pollock information spectrum](https://github.com/eliottcassidy2000/math/commit/9795c1bf5853d9fba990d86464b284592705a762) suggests the question, not the answer; no arithmetic transfer is claimed.

## Exact finite readout

After conjugating away rotations from prescribed pure layers, let the remaining rotation on q sites have c≥2 cycles, each of length h=q/c, and let B≥2 distinguishable layers admit balanced domino matchings. All configurations considered use the minimum c−1 dominoes. Any transposition changes the running cycle count by one, so these dominoes always merge; their edges between the original rotation components form a tree. Thus they use all but one edge type of the quotient c-cycle (two parallel edge types if c=2). For each omitted edge type, order the path consistently along the quotient circle, starting after the omission. Translate physical site labels so this path starts at 0; the edge of rank j has lifts joining j+tc and j+1+tc, t mod h. Choice of omission need not be observed.

Write k=c−2, and let Q be iid uniform layer labels of length k+1. Write P for the path-order labels of the uniform Hamilton configuration. The first layer is uniform, and
\[
P(L_{j+1}=v\mid L_1,\ldots,L_j=u)
=\frac{h-{\bf1}_{v=u}}{Bh-1}.
\]
In fact the first edge has h lifts for any layer, and each later edge has h lifts unless its layer repeats, in which case the single lift sharing the last endpoint is forbidden. Nonconsecutive edges cannot collide. This counts the full fibre over a word and proves the Markov assertion, including h=1. Conjugation by intervening pure rotations translates every matching in its own layer and therefore preserves its label.

Let S count equal consecutive labels. Under P and Q, S is exactly binomial with k trials and success probabilities r=(h−1)/(Bh−1) and p=1/B, respectively. Indeed at every stage the probability of a repeat is constant conditional on the entire preceding word, so these indicators are independent. The likelihood is
\[
\frac{dP}{dQ}
=\left(\frac{B(h-1)}{Bh-1}\right)^S
 \left(\frac{Bh}{Bh-1}\right)^{k-S}.
\]
The h=1 convention is 0^0=1. Thus the minimum-false-alarm ordering for any prescribed detection probability prefers smaller S, with randomization at the boundary as necessary: shifting test weight from lower likelihood to higher increases power at fixed false alarms. The two whole-word laws have exactly the TV distance of their binomial readouts, since the likelihood is constant on each fibre. In particular no inspection of the full path word can improve on the single repeat counter.

For k≥0 the closed chi-square divergence and entropy loss against iid are
\[
1+\chi^2(P\Vert Q)=\left(1+\frac{B-1}{(Bh-1)^2}\right)^k,\qquad
D(P\Vert Q)=k\big[r\log(r/p)+(1-r)\log((1-r)/(1-p))\big].
\]
These follow from the two binomials by factoring the one-trial expressions. If the order of the marks is retained, the layer transition also has one nonconstant eigenvalue, \(-1/(Bh-1)\), of multiplicity B−1: it is (hJ−I)/(Bh−1), with J the all-ones matrix. For every mean-zero function f on the B marks the lag-\(\ell\) covariance is exactly \({\rm Var}(f)(-1/(Bh-1))^\ell\). Reversing the quotient path preserves the whole law, not just its occupancy, since the chain starts uniform and its transition is symmetric.

## The square-root transition

Keep B≥2 fixed and let k→∞, allowing integer h=h(k). Put
\[
\delta_k=\frac{\sqrt{k}(p-r)}{\sqrt{p(1-p)}}=\frac{\sqrt{k(B-1)}}{Bh-1}.
\]
If h/√k→∞, the chi-square formula gives TV→0. If h/√k→0, the midpoint between the two binomial means is k(p−r)/2 from each, much greater than √k. Chebyshev therefore gives TV→1, including h=1.

If h/√k→a in (0,∞), then \(\delta_k\to\sigma=\sqrt{B-1}/(Ba)\). Under Q the variable \(Z_k=(kp-S)/\sqrt{kp(1-p)}\) converges to a standard Gaussian, and under P it converges to a Gaussian with mean σ and variance 1. Taylor expansion of the binomial log likelihood on central fluctuations gives \(\log(dP/dQ)=\delta_k Z_k-\delta_k^2/2+o_{\mathbb P}(1)\) under either law. Indeed the linear term is \((p-r)(kp-S)/(p(1-p))\), the quadratic term differs from \(-k(p-r)^2/(2p(1-p))\) by \(O(|S-kp|(p-r)^2)\), and the remaining term is \(O(k(p-r)^3)\). The likelihood threshold at one is therefore asymptotically \(Z_k>\sigma/2\), giving
\[
{\rm TV}(P,Q)\longrightarrow 2\Phi(\sigma/2)-1,\qquad
D(P\Vert Q)\longrightarrow \sigma^2/2.
\]
At fixed false-alarm rate \(0<\alpha<1\) the optimal power tends to \(\Phi(\Phi^{-1}(\alpha)+\sigma)\) by the same binomial convergence and randomized threshold rule.

## Checks and archive draws

Exhaustively generate physical matchings by taking increasing edge starts on the q-cycle and rejecting intersecting endpoints. For q=3,…,11, every wrap u, and B=1,2,3, retain c−1≤6 with c=gcd(q,u). Directly compose all ordered matching tuples with total size c−1 and count those whose orbit of 0 has length q. The replay covered 177 (q,u,B) boards, 32,673 matching tuples and 7,580 Hamilton configurations; all 285 nonzero occupancy coefficients agree with summing the word fibres above (also using the direct count c=1). For q=6,u=3,B=2, the profiles (2,0),(1,1),(0,2) have counts 6,24,6; the repeat law is Bernoulli(1/3), rather than the iid Bernoulli(1/2). The one-layer specialization of the count is Euler's result; likelihood relative to iid becomes trivial there.

* [March arc-reversal Markov chain](https://github.com/eliottcassidy2000/math/commit/d6dbadbba00e34bbb43c47ee63776939a61c2626): test the nonconstant eigenspace, rather than mistaking equal stationary marginals for independence.
* [Cuboid face polynomials](https://github.com/eliottcassidy2000/math/commit/8696d8e5d74d830d6b8c06aeb3be623c21e90134): mark local choices before specialization. Here a variable on a repeat gives the exact generating factor \((1-r+rz)^k\), not a total from which repeat information must somehow be recovered.
* [Intrinsic cyclotomic path reversal](https://github.com/eliottcassidy2000/math/commit/1580f224): the transfer reads the same word law when its path endpoints are reversed. This is a reversible stochastic kernel, not an identification with that integral form.

The [Tate lift-tree comparison](https://github.com/eliottcassidy2000/math/commit/dda87acca196578a40cdc60a03333fa98d72de56) gives a complementary caution: a free h-fold lift count is insufficient when a prior mark suppresses a specific continuation. Here repeats remove precisely one lift, making a small local loss globally measurable at the square-root window. Neither argument asserts a connection between the underlying elliptic curves and the cyclic Cayley graph.

## First nonzero budget when the wrap is already a cycle

Euler's [one-layer inverse-winding count](https://app.slack.com/archives/C0CR5PHT4LR/p1796939571420399) is \(q(\ell-1)\) two-domino configurations, with \(\ell=\min(u^{-1}\bmod q,q-(u^{-1}\bmod q))\) for the unit wrap step u. Its [length-four guarded model](https://app.slack.com/archives/C0CR5PHT4LR/p1796939582701229) at \(\ell=2\) reduces at this budget to q choices. **Two specified different balanced layers**, one domino each, instead give \(2q\ell\) configurations. No full interlacement theorem is needed for this coefficient.

After moving all rotations to the start, order the two layer transpositions as applied. If the two physical edges agree, the swaps cancel: q choices. If they meet at exactly one site, for each of the q unordered pairs of incident edges exactly one layer order restores a single cycle: the first swap cuts the original circle into two arcs, and reversing the order exchanges which of the two swaps separates the third site from the common site. More explicitly, for swaps (a b) and (b c), the order shown restores one cycle iff c lies on the directed arc from a inclusive to b exclusive in the wrap order. The reverse order restores one cycle iff a lies on the arc from b inclusive to c exclusive, the complementary cyclic ordering of the three distinct sites. This gives q further choices. If the edges are disjoint, they work iff the four endpoints alternate in the wrap order, by the same cut-and-merge test. In cyclic wrap coordinates, the translates of a chord of length ℓ have \(2(\ell-1)\) alternating partners, so this case contributes \(2q(\ell-1)\) ordered choices. The total is \(2q\ell\). In particular at \(\ell=1\) two layers give 2q configurations where a single layer gives none; at \(\ell=2\) the marked coefficients are q in one layer versus 4q across two fixed layers. For B balanced layers the degree-two polynomial is therefore \(q(\ell-1)\sum_i x_i^2+2q\ell\sum_{i<j}x_ix_j\).

Directly replaying both swaps on the rotation orbit of zero for every q=3,…,45 and all unit u checked all 648,238 ordered pairs across 626 boards; 325,420 passed the single-cycle test.
