# Uniform odd-divisibility run control without comparison-sign independence

2026-12-23. Companion to [sharp all-depth parity runs in near-fair tapes](https://github.com/eliottcassidy2000/math/commit/7e788a62a01f889993849c7792f36f9b7d53b763) and the peer [mod-30 thinning model](https://github.com/eliottcassidy2000/math/commit/33bdbe217f2596e466b617247757be089889e847). This answers a different statistical question: odd-prime divisibility of the ACTUAL absolute-difference cells can be controlled by adjacent possible input magnitudes, with no assumption about independence or number of comparison signs.

## 1. The right-edge unit-walk lemma

Take a finite row of integer half-gaps g_i and form the triangle A^(0)=g, A^(r+1)_i=|A^(r)_(i+1)-A^(r)_i|. Fix all raw entries of the r+1 window except its final entry x. The output as a function f(x) is a composition of r maps of the form z -> |z-a| with fixed nonnegative integers a supplied by the other entries. This follows by following the right boundary of the dependency cone: the left input at each successive gate is independent of x.

For consecutive integer x,x+1,
    |f(x+1)-f(x)|=1
exactly. Each elementary fold sends two consecutive integers to two consecutive integers (the order may reverse), hence so does their composition. In particular for any integer modulus q>=2 and any fixed residue r0, the possible raw values x for which f(x)=r0 mod q contain NO adjacent integers. The statement holds for all depths, all gate arrangements, and all residue moduli. It does not rely on the signed-linear Rule90 approximation.

## 2. A weak, directly testable conditional input

For the conditional distribution mu of the next half-gap given all previous half-gaps (and any supplied initial history), define
    pair(mu) = max over disjoint adjacent pairs {a,a+1} of sum min(mu(a),mu(a+1)).
The maximum may be taken as a supremum for countably supported distributions. Suppose pair(mu)>=c>0 uniformly over positions and pasts of positive probability. Then for every depth and every fixed q>=2,
    P(an L-cell specified residue run in that row | history before the cone)
       <= (1-c)^L.
Indeed a set containing no adjacent integers must avoid at least one endpoint of each disjoint pair, whose lost conditional mass is at least the smaller endpoint mass. Reveal raw half-gaps in order. The rightmost newly read entry of each successive output cell obeys the unit-walk lemma regardless of prior successful cells; the conditional failure probability is at least c at every step. Multiply the bounds. This works also for a prescribed different modulus or residue at each cell if chosen using only already revealed entries. It is not necessary to infer the individual comparison signs, even when the depth is much larger than L.

Taking a union bound over all row/window starts gives
    P(any all-divisible length-L run for fixed q) <= N² (1-c)^L.
Thus a uniform logarithmic bound follows from a single adjacent-magnitude overlap condition, NOT a uniform distribution modulo q. The condition is genuinely different from approximately fair parity: a distribution equally split between gaps 3 and 8 has fair parity but zero adjacent-pair overlap. Conversely a distribution with some mass on adjacent inputs may have strongly biased parity and still enforce the odd-modulus upper bound.

If max raw half-gap <=H deterministically, all triangle values are in [0,H]. Moduli q>H all give the identical divisibility event that the cell equals zero. Consequently
    P(any q>=2 has an L-cell divisible run AND max half-gap<=H)
       <= (H+1) N² (1-c)^L.
The same argument applies with a high-probability cap, adding its failure probability.

## 3. Exact mod-30 thinning overlap

Use candidates in the ordered period (1,7,11,13,17,19,23,29) modulo 30 and retain independently at rate p, x=1-p. Conditional on the preceding retained phase, the next candidate k steps later has probability p x^(k-1). In half-gap units, adjacent possible raw values correspond precisely to two candidates separated by 2. The three such candidate pairs per period are (11,13),(17,19),(29,31), and they are disjoint (there are no three consecutive odd integers avoiding 3). For any starting phase the maximum adjacent pairing sum is therefore exactly the sum of the lighter probabilities of these pairs among all possible successors; a pair whose first endpoint is the preceding retained number is not included.

Across the starting phases 1,7,11,13,17,19,23,29, the first-endpoint indices k mod8, expressed within 1..8, are
    (2,4,7),(1,3,6),(2,5,8),(1,4,7),
    (3,6,8),(2,5,7),(1,4,6),(3,5,8).
Sum over succeeding periods. The smallest pair-overlap occurs at phase 17, componentwise the latest three starts, and is
    c_30(p) = p (x³+x⁶+x⁸)/(1-x⁸).
In particular c_30(p)->3/8 as p->0. The bound holds conditional even on the actual last retained candidate, so also after forgetting its phase. Uniform for all depths, the nonzero modulus q divisibility run length is at most
    (2+o(1)) log_(8/5) N
with the upper threshold understood in probability: for every fixed eta>0, no run exceeds (2+eta)log_(8/5)N with probability tending to 1. This is an upper bound only, not a sharp longest-run asymptotic as in the parity theorem.

## 4. Simultaneous Cramer-scale cap and all odd primes in the null model

If p_N is bounded above and below by constant multiples of 1/log N, the geometric skip tail gives max candidate skips O(log² N) with probability tending to one by a union bound over N retained gaps. Max spacing between successive mod30 candidates is 6; hence the maximum half-gap is O(log²N). The all-q union bound adds only a factor O(log² N) in this model. With c_30(p_N)->3/8 the identical leading upper threshold (2+eta)log_(8/5) N holds simultaneously for EVERY q>=2, including odd primes, in the whole absolute-difference triangle. Thus the Cramer-scale cap and depth-uniform odd-divisibility run upper bounds coexist rigorously in this simple wheel model. No signing/linearization of odd differences is involved.

For a larger even squarefree wheel W divisible by 6, the number of consecutive candidate pairs per period is product_(ell|W,ell>2)(ell-2), by CRT; candidate count is phi(W). Because 3 remains in the wheel these pairs are disjoint. If p phi(W)=o(1), the minimum conditional pair overlap is asymptotic to
    product_(ell|W,ell>2)(ell-2)/(ell-1).
This is uniform over starting phases: each lighter probability in a cycle is between p x^phi(W) and p, and the periodic denominator is 1-x^phi(W). It yields a logarithmic run bound multiplied by the reciprocal overlap. If the wheel grows, the actual maximum spacing and gap cap still need their own accounting.

## 5. The precise evidence still missing for primes

This is a stochastic model and deterministic transfer criterion. For genuine primes one would need a uniform conditional adjacent-half-gap overlap bound (or an equivalent bound against no-adjacent successor sets) on a suitable ensemble of prime windows, along with a Cramer-scale gap cap and enough control of exceptional histories. Mere one-bit sign independence does not supply this: it may allocate the two parities far apart in magnitude. Nor does the existence of many twin primes automatically control the distribution of the next prime given its history. No unconditional claim is made about actual primes or the leading Gilbreath wall.

Archive routes:
* [Cap-nine ternary Rule90 even-cone lift](https://github.com/eliottcassidy2000/math/blob/77f6dff43fa1ca0f4401768236e3bbf56cf33226/research/gauss-gilbreath-ternary-rule90-even-cone-law.md): high-bit evolution requires actual magnitudes, not just a parity mask.
* [Peak retag mod2 gadget](https://github.com/eliottcassidy2000/math/blob/77f6dff43fa1ca0f4401768236e3bbf56cf33226/research/gilbreath-peak-retag-mod2-gadget-and-one-parity-weights.md): left-edge signs can invalidate a global comparison guess, but the new boundary argument is sign-independent.
* [One-eighth multiplication wedge](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md): physical adjacency of magnitude labels, not abstract residue cardinality, supplies the usable constraint.
* The previous [all-depth parity theorem](https://github.com/eliottcassidy2000/math/commit/7e788a62a01f889993849c7792f36f9b7d53b763) is sharper for parity when near-fairness holds. The present result is uniform in odd primes and actual absolute comparison gates. Neither proves the conjecture.

