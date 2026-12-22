# Collatz: explicit orbit-sparsity exponent, summable physical carry, and stronger entropy fence

2026-12-22. A direct signed proof using the actual image-fiber injection, exact parity-word census and uniform interval induction. This develops the previous [height–factor complexity theorem](https://github.com/eliottcassidy2000/math/blob/9cef0529b2e80e13b6c82c100a6d0f3d687dea1d/research/hadamard-collatz-height-factor-repetition-morphic-parity-obstructions.md). The literature already contains orbit Banach-density zero bounds, e.g. [Garcia–Tal, A note on the generalized 3n+1 problem, Acta Arith. 90 (1999), 245–250, equation (6) and Corollary 1](https://matwbn.icm.edu.pl/ksiazki/aa/aa90/aa9033.pdf). Reciprocal summability follows from their interval bound; no claim of its historical novelty. Here the exponent is explicit, elementary and works for the two signed rails without importing a stopping-time record.

Let T_σ be the positive shortcut (σ=±1). Let A be any subset of positive integers with no same-time collisions: distinct x,y∈A have distinct T_σ^t(x),T_σ^t(y) for every t≥0. The set of states in any non-eventually-periodic positive orbit has this property by determinism. Put a=log₂3, q=1/a, H=h₂(q)=0.9499555271883304… (binary entropy).

**Theorem.** For every η>H, there is a constant C_η uniform over such sets A and integer intervals I of length X≥1 such that
 # (A∩I) ≤ C_η X^η.
Thus any nonperiodic positive orbit has absolutely summable reciprocals, even raised to every power η'>H. More precisely its high-state tail ∑_{x_j≥Y}1/x_j=O_η(Y^{η−1}). The cumulative signed log correction converges, and the leading coefficient 3^{R_t}/2^t tends to infinity on every nonperiodic positive orbit.

## 1. Uniform interval contraction, not probabilistic orbit behavior

Choose p satisfying 1/2<p<q and h₂(p)<η. Set t=floor(log₂ X) for X≥2. Every length-t parity word is realized by one residue class modulo 2^t. On an arbitrary interval I of length X the number of starts for each word is ≤X/2^t+1≤3. There are at most 2^{t h₂(p)} words with ≥pt odd bits, by the fixed-weight binomial upper bound (use the exponential generating sum, or Chernoff for exact counts). These slow words therefore pay at most 3X^{h₂(p)} starting sites, independently of which positions of the interval are on the physical orbit.

For fast words r<pt, write the exact affine iterate T_σ^t(n)=3^r n/2^t+σ C_w/2^t. The additive term is bounded by (3/2)^t (each step's normalized correction is at most 1/2 followed by slopes at most3/2). Holding r fixed, all images of the fast starts in I lie in a real interval of length ≤3^r X/2^t+(3/2)^t ≤3X^β, β=ap<1. The interval *position* may be huge and depend on r, but its length is controlled. Round to an integer interval of length ceil(4X^β)+1.

The images T_σ^t(A) are again a same-time collision-free set: if two of them coalesce or are equal, then the original A coalesces. Crucially, retain each r-bank as an actual image interval; do not replace the whole orbit by independent parity draws. Let F(X) be the supremum of occupancy over same-time collision-free sets and intervals of integer length X. We have the exact recursive inequality
 F(X) ≤ 3X^{h₂(p)}+(t+1)F(ceil(4X^β)+1).
For sufficiently large X the argument of F is smaller than X, and (t+1)(ceil(4X^β)+1)^η≤X^η/2. Choosing C_η≥6 large enough for the finite initial range and inducting on X yields the theorem. This works equally for σ=−1: the signed affine remainder moves the image interval but does not change its length.

As a simple nonrecursive explicit power saving on [1,X], one can use the accelerated odd map, split s steps by total halving count E≥(23/14)s, s=floor((3/5)log₂ X), and the exact geometric census on odd sources. The Chernoff weight z=18/23 gives ρ=(9/14)(23/18)^{23/14}≤2^{-1/18}; the slow-word count is ≤2^{(23/14)s}ρ^s, while the fast images are ≤X 2^{-s/18}+(3/2)^s. Thus reachable odd states ≤4X^{29/30}. This is a simpler check with no inductive constants. Exact inequalities: 2^14·9^252·23^414<14^252·18^414 and 3^63<2^100. The uniform interval induction above gives the sharper entropy-limit exponent H.

## 2. Summability, exact signed shadow, and positive discrepancy escape

Dyadic shells: for η in (H,1), occupancy below X≤C_η X^η, and
 Σ_{j: x_j≥Y} 1/x_j ≤ C'_η Y^{η−1}.
Since x_j→∞ along a nonperiodic orbit, the whole reciprocal time-series converges (for a cycle one must distinguish repeated time-series from its finite set of heights). Thus
 P_t=∏_{0≤j<t, x_j odd}(1+σ/(3x_j))
converges to some P∞∈(0,∞). For σ=−1 no factor vanishes on the positive integers. The exact marked equality
 x_t=x_0·(3^{R_t}/2^t)P_t
now says log₂ x_t = log₂(x_0 P∞)+aR_t−t+o(1), not merely an o(t) or O(log t) statement. In particular aR_t−t→+∞. For a hypothetical no-descent nonperiodic seed n, the whole correction satisfies |log P∞|≤C''_η n^{η−1}. The same integer mark controls the real error at *every* future depth; constant multiplicative shadow does not prove a future descent.

For accelerated odd times m_j, exponents E_j, write q_j=2^{E_j}/3^j. The ordered carry formula gives
 q_j m_j = m_0+(σ/3)Σ_{i<j}q_i → finite positive C.
Thus the sum Σ_i q_i converges in the real embedding (q_i≈C/m_i), and in Q₂ it converges to −3m_0/σ by the exact affine prefix identity, since E_j≥j. On + the real sum is positive and its 2-adic value is negative rational; on − the real limit is strictly below the rational 2-adic value. This is not a contradiction: same rational partial sums have different limits in distinct completions. It isolates the missing comparison principle rather than silently imposing a global equality.

## 3. New logarithmic entropy floor

Use the repeated-factor inequality 2^L≤M(P(L)), M(t)=max_{j≤t}x_j. If R_t≤qt+κ log₂ t+O(1), the finite correction bound now gives M(t)=O(t^{aκ}) on BOTH signs (no +1/6 surcharge). Therefore parity entropy h≥1/(aκ). More strongly the uniform occupancy theorem gives t+1≤C_η M(t)^η, hence
 limsup_{t→∞} (aR_t−t)/log₂ t ≥ 1/η
for every η>H (apply the log shadow at the maximizing time j≤t, using the bounded log correction). Let η decrease to H:
 limsup (R_t−qt)/log₂t ≥ 1/(a H) = 0.6641676747109179… .
This is a strengthened physical-height inventory relative to the elementary harmonic 1/6-log correction. It is not a bound forcing finite stopping time: pathological high discrepancy orbits can still survive.

## 4. Canonical inverse menus: exact density and power-bound connection

For fixed s, choose the least positive odd cp3 source of each reachable odd cp3 s-step accelerated endpoint. The representative set has same-time injectivity at time s (not necessarily all times), and its natural density decreases with s. For each odd endpoint residue mod 2·3^{s+1}, the minimal admissible total halving E is read by the finite inverse recursion x←(2^a x−σ)/3, requiring x coprime to3 at each step. A legal least-exponent path exists with a≤4 each step; beyond sufficiently large y the affine minimal source is attained by a word with smallest E, ties resolved by affine constants. Thus density d_s=(1/6)∑_{z mod 3^{s+1},3∤z}2^{-E(z)}. Equal densities for σ=± follow by negating the residue. Exact small menu values computed by inverse recursion: d₁=9/32=.28125, d₂=.23828125, d₃=.20458984375, d₄=.1785888671875, d₅=.158111572265625, d₆=.141391754150390625, d₇=.12729740142822265625. The slow/fast argument (fix s first, then X→∞) directly shows d_s→0 exponentially: slow source cylinders pay a geometric Chernoff tail, fast images inject into a shrinking real interval. These are canonical inverse-density menus, not evidence that a specified fixed multiplier has descended.

Three archive routes:
- [Collatz repeated-110 bidirectional CRT descent bank](https://github.com/eliottcassidy2000/math/blob/58d150226f5a0b2f716491ee115e8f6824a07732/research/hadamard-collatz-110-inverse-rigidity-and-bidirectional-crt-descent-bank.md) retains actual marked same-endpoint receipts.
- [Collatz ordered discrepancy identity](https://github.com/eliottcassidy2000/math/blob/c6b7276d904ae7d68f1c3384e60723401249097f/05-knowledge/results/collatz_guards_20260921_discrepancy.md) supplies the exact signed carry sum, now convergent instead of only bounded-strip estimates.
- [Haar-Markov exact source counts](https://github.com/eliottcassidy2000/math/commit/246ccb871fdd758b81bd2002dba09ec60799b470) supplies the distinction between a count of residue cylinders and an actual integer trajectory.
The factor-growth entropy result is a direct extension of Hardy/Erdős's recent repeat receipt. The novelty claimed here is the explicit elementary entropy-limit exponent and its signed marked consequences, not the original qualitative Banach-density or reciprocal-summability theorem.