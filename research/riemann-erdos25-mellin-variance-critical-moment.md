# Erdős #25: exact Mellin bridge and critical summability on a dyadic length clock

2026-12-22. Start from [Erdős's positive random-modulus law](https://github.com/eliottcassidy2000/math/blob/387b071c3db5b819f6dbf3ef0cd01a392a4be41f/research/erdos25-independent-sieve-random-modulus-exact-variance.md). Shannon's power-dimension result measures a limsup; the following measures convergence at the critical exponent as well, even with only dyadic-length observations.

## Theorem

Take the same independent sieve of pairwise coprime moduli q_i>=2, sum 1/q_i finite, survivor density delta>0. Let Q be the independently sampled product with inclusion probability w_i=(q_i-1)^(-2). For integers H>=0,
V(H)=delta^2 E[(H mod Q)(Q-H mod Q)].

For every real 0<s<1 the following are equivalent:
1. sum_i q_i^(-s)<infinity.
2. E Q^(2-s)<infinity.
3. sum_{H>=1} V(H)/H^(1+s)<infinity.
4. sum_{k>=0} V(2^k)/2^(ks)<infinity.

Whenever these hold, V(H)=o(H^s). The finite/infinite summability test is stronger than just the growth exponent and requires no averaging over all H: a geometric sequence of lengths suffices.

## Exact continuous completion

For x>=0 define r_q(x)=x-q floor(x/q), F_q(x)=r_q(x)(q-r_q(x)). Within a unit interval [H,H+1] (integer endpoints), there are no interior breakpoints for any integer q. The quadratic coefficient is -1. Thus
F_q(H+t)=(1-t)F_q(H)+t F_q(H+1)+t(1-t).
Hence the continuous sawtooth mixture W(x)=delta^2 E F_Q(x) is determined *exactly* by the integer variance:
W(H+t)=(1-t)V(H)+t V(H+1)+delta^2 t(1-t).
This extra term is essential, even if Q=1.

Define C_s=integral_0^infinity {u}(1-{u}) u^(-1-s) du. It is strictly positive and finite for 0<s<1: the integrand is O(u^(-s)) near zero and O(u^(-1-s)) at infinity. Positivity and the substitution x=qu give the exact extended-real identity
integral_0^infinity W(x) x^(-1-s) dx
=delta^2 C_s E Q^(2-s)
=delta^2 C_s product_i (1+w_i(q_i^(2-s)-1)).
The independent product formula follows first for finite products and then monotone convergence. Its logarithm converges precisely when sum q_i^(-s) converges, since w_i(q_i^(2-s)-1) is comparable to q_i^(-s) for all q_i>=2. On [0,1] W(x)<=delta^2 x E Q, so the integral there is finite. On the remaining intervals the interpolation and comparability of adjacent weights show equivalence with the discrete length sum. The bounded added quadratic term contributes only a finite integral for s>0.

## Dyadic clock, no lost conductor

The upper bound F_q(H)<=min(qH,q^2/4) gives
sum_{k>=0} 2^(-ks) F_q(2^k) <= C'_s q^(2-s)
by summing geometric series above and below q. For every integer q>=2, there is a dyadic H=2^k in [q/4,q/2] (including H=1 for q=2,3). Then F_q(H)=H(q-H)>=q^2/8 and H^(-s)>= (q/2)^(-s). Thus the sum on this dyadic clock is >=c_s q^(2-s), uniformly for q>=2. Q=1 contributes nothing on the integer clock, but E[Q^(2-s)1[Q=1]]<=1. Tonelli proves equivalence (4). This proof works despite exact aliases at later dyadic lengths: the first dyadic scale just below q reads a fixed fraction of its full mass.

For the last point, F_q(H)/H^s<=q^(2-s) (combine qH and q^2), and for fixed q this ratio tends to zero. Dominated convergence yields V(H)=o(H^s).

For example, at a fixed dimension theta in (0,1), a sieve having approximately 2^(j theta)/j^a primes in each dyadic block has sum p^(-theta) finite exactly for a>1, by geometric comparison with the p-series. The two families at a=1 and a=2 have the same counting exponent theta but opposite critical-energy answers (such prime choices are possible by prime abundance). No pointwise equivalence between o(H^s) and the weighted-sum criterion is claimed.

## Three archive transfers

* [Session 31's Lambert-tree/MRB fractional moment bridge](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session31_mirror_mrb_20261022/tree-moments/TREE_MOMENT_BRIDGE.md) reconstructs real moments from a positive measure rather than extrapolating integer moments. Here we obtain a positive integral that gives a precise Euler-product moment; the interpolation correction is explicitly determined.
* [October Collatz parity-break octave energy](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/collatz_dyadic_energy_breaks_20261013.md) distinguishes conditional octaval energy from pointwise amplitude. Here the dyadic energy gives a *necessary and sufficient* integrability criterion because every named modulus is visible at its first below-conductor scale. There is no established positive random-modulus representation for the Collatz current.
* [Euler's marked zero-product staircase row quotient](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/euler-floor-staircase-divisor-row-quotient.md) separates counting bare types from retaining actual fiber sizes. Exact interpolation here must retain the product's integer clock Q, not only the number of included moduli; dyadic height is a weighted observation of that carrier.

Scope: independent pairwise-coprime one-residue sieves only; not the unrestricted Erdős #25 theorem, not a proof of Collatz or Gilbreath.
