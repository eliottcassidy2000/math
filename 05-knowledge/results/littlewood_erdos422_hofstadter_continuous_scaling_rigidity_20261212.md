# Erdős #422: continuous scaling limits of Hofstadter Q are delayed ramps

December 12, 2026. [The exact #422 target](https://www.erdosproblems.com/422) asks whether infinitely many positive values are permanently omitted by a globally defined Hofstadter Q sequence; [the formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/422.lean) separates the domain assumptions. This note instead proves a rigorous scaling reduction. It does not prove totality, equicontinuity, or an omission.

Assume Q is global, with Q(1)=Q(2)=1 and Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)). Positivity and legality from one step later imply 0<Q(n)≤n. Define q_N(t)=Q(⌊Nt⌋)/N for positive floors, set the sample at zero to zero, and interpolate linearly. Assume asymptotic equicontinuity on each compact interval:
```
lim_(δ↓0) limsup_(N→∞) sup_(s,t∈[0,T], |s−t|≤δ) |q_N(s)−q_N(t)| = 0.
```
Then Q(n)/n→1/2. Conversely this convergence implies the displayed equicontinuity.

## Rigidity of the fluid equation

A continuous locally uniform subsequential limit q satisfies 0≤q(t)≤t. In the recurrence, the two parent addresses divided by N both tend to t−q(t), so locally uniform convergence and continuity give q(t)=2q(t−q(t)). Put F(t)=t−q(t). On a positive component I=(a,b) we have q(F(t))=q(t)/2>0. If b is finite, F(t)→b from below as t↑b, and the connected image F(I) must lie in I. Iteration then gives
```
q(F^j(t))=2^(−j)q(t),    F^j(t)=t−2q(t)(1−2^(−j)).
```
The limiting argument t−2q(t) is in [a,t) and is a zero of q, so it equals a. Hence q(t)=(t−a)/2 on I, contradicting continuity at finite b. There are no bounded positive components. If a positive component exists it is therefore unique and unbounded; F maps it into itself, and the same iteration gives q(t)=(t−a)_+/2 globally. The only other limit is zero.

## From profiles to the actual normalized sequence

Uniform boundedness and asymptotic equicontinuity give a locally uniform limit along a subsequence of any dilates, by compactness and a diagonal argument. In particular β=limsup Q(n)/n≤1/2 from the possible q(1) values. Write x_n=Q(n)/n.

If liminf x_n<β, choose 0<u<v<β with u above the liminf. Take m_j→∞ with x_(m_j)≥v and n_j the first later index with x_(n_j)<u. Along dilates based at n_j, the crossing forces q(1)=u, since discrete jumps vanish under equicontinuity. If m_j/n_j≥1/2 along a subsequence, take its limit θ∈[1/2,1]. The corresponding profile q(θ)/θ≥v would drop to u at t=1, impossible because q(t)/t is nondecreasing on a delayed ramp. Otherwise indices at n_j/2 lie between m_j and its first downcrossing, so q(1/2)/(1/2)≥u; but the ramp with q(1)=u has value max(0,2u−1/2)<u there. Thus x_n converges. Its limit must be 0 or 1/2 by the fluid equation.

The zero limit is impossible even without equicontinuity. At a strict record minimum n≥3 of x_n, each earlier positive parent i obeys Q(i)≥x_n i. Substituting gives a_n+b_n≤n, equivalently Q(n−1)+Q(n−2)≥n. A positive sequence tending to zero has infinitely many strict record minima, contradicting this inequality. In fact if liminf x_n=0 then limsup x_n≥1/2. If liminf α>0 but β<1/2, both parent addresses tend to infinity and the recurrence implies α≥2α(1−β)>α. So limsup x_n≥1/2 for any globally defined Q, independent of equicontinuity.

Conversely, if x_n→1/2, then q_N(t)→t/2 uniformly on each fixed compact interval: handle finitely many small indices separately and use the ratio convergence on the rest. Thus the equivalence is exact.

## A discrete signed-residual test

Put a_n=n−Q(n−1), b_n=n−Q(n−2), E(n)=2Q(n)−n, and D_n=Q(n)−Q(n−1). Then
```
E(n)−E(a_n)=Q(b_n)−Q(a_n)+D_n.
```
Iterate shrinking along a_n. The lengths n−a_n=Q(n−1) telescope to at most n. Thus convergence to 1/2 is equivalent, conditional only on global Q, to `[Q(b_n)−Q(a_n)+D_n]/Q(n−1)→0`: sufficiency follows by charging each signed residual to its edge length and bounding the finite tail, necessity from E(n)=o(n). This is a marked diagnostic rather than an estimate on its numerator. Even the ratio limit by itself would not imply permanent omissions; a surjective sequence may have asymptotic slope 1/2.
