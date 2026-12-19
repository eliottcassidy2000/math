# Exact worst binary feeder for the fixed Gilbreath synchronizer

This sharpens the [two-pulse witness](https://github.com/eliottcassidy2000/math/blob/659bda0b83fe18566a2dd9ec7ab9a0a401c18ba3/research/weil-gilbreath-fixed-synchronizer-nondyadic-staircase-lower-bound.md). It settles the worst time among **binary feeders of one hot slot**, not among arbitrary integer strips. The moving boundary is constantly one, as in the synthetic append word 1,2,2,... after its launch. Time starts at the moving boundary convention of that note.

## All-prefix minimizer

If the hot slot has position p=d+1, with all p−1 preceding slots binary, its feeder at time t≥1 has the form over F₂
```
f(t−1) = binom(t−1,d) + sum_{i<d} a_i binom(t−1,i).
```
Every lower coefficient vector occurs. For example the output's d-th binary forward difference is the constant boundary one by successive backward-to-left differences. Its first d outputs determine the d entrance bits by unit-triangular backwards differencing (equivalently, use the first d terms of the Pascal expansion of the initial state). The top coefficient is 1. With no preceding slots d=0, just use the constant one. Here binomial values are taken modulo two.

Among all those phases, the pure last term g_d(j)=binom(j,d) mod 2 has the least number of ones in **every** prefix j=0,...,T−1 simultaneously:
```
min_a count_{0<=j<T} f(j) = #{0<=j<T : (j & d)=d}.
```
To prove this use the period M, the least power of two strictly greater than d. Split it at m=M/2 and write d=m+e. Lucas's parity formula writes any phase as halves (u,u XOR v), with u arbitrary, and v in the analogous degree-e family. This follows since the lower m Pascal functions form a basis on m indices. For T=LM+s, each pair of positions with v_i=1 contributes L to the completed periods and additionally one only if both positions lie in the prefix of length s, after minimizing over u_i. Indeed u_i=0 already minimizes all these costs: the first position is zero and the second one. If v_i=0 take both zero. Thus the reduced objective is L times the total weight of v and the prefix weight through max(0,s−m), both simultaneously minimized by the induction hypothesis at e. The base d=0 is constant one. This yields exactly (0,g_e)=g_d in the two halves and proves the formula also for arbitrarily many periods. The phase minimizing every prefix at once is unique, since all prefix counts determine the word and the lower Pascal functions are independent.

## Consequence for worst cooling and mergers

Starting at cap H, the hot slot first becomes binary on pulse number h=H−1; feeding it zero does nothing and feeding one reduces its height by one while hot. The pair H and H−2 coalesces at that same pulse, and not before. At fixed p the latest possible pulse h is exactly one plus the h-th nonnegative supermask of p−1, counting the first supermask as number one. This follows directly from the prefix theorem and is attained by a single named entrance phase.

For a width n let q be the largest power of two not exceeding n, and let D be the largest allowed slot p≤n of the form 2q−2^a, including p=q. Maximizing over binary feeder positions gives:
- H=2: n.
- odd H≥3: q(H−1).
- even H≥4: q(H−2)+D.

Here is why no other binary feeder beats the stated witnesses. For p≤q the period divides q and there is at least one pulse in every q steps. For p>q the period is 2q. Since p≤n<2q there is at least one zero bit in p−1 below its top bit, and hence at least two pulses per period. For even h this gives at most qh and p=q attains it. For odd h=2l+1≥3, if there are at least two such zero bits there are at least four pulses per period, so the h-th arrives by 2q ceil(h/4)≤2ql. If there is exactly one zero bit, the two pulses are at p and 2q within each period, so the h-th arrives at 2ql+p, largest at p=D. For h=1 the first possible pulse for the minimizing phase is at p. These are times for the specified hot slot; put zeros downstream if a full-strip binary-feeder test is desired, or use this as the exact optimum of the single marked channel.

At width 7 and cap 4 the extremal feeder has pulses at 7,8,15. The proof rules out every competing *binary* phase, not just the two-pulse construction. As a guardrail, the quotient envelope allowing genuinely nonbinary feeding remains hot longer in some cases and is not an exact realizability test. The unresolved problem is whether actual nonbinary ancestors can beat this optimum. These are synthetic controls, not guaranteed prime gaps.

Exact check: for d=0,...,10 enumerated all 2,047 phases and compared pointwise minima on all 273 nonempty prefixes through three dyadic periods. All agree with the supermask formula. The fold proof supplies the unrestricted result.
