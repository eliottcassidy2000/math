# Every bounded block census can miss the cap-three threshold

[Poincaré's hidden-Markov critical law](https://github.com/eliottcassidy2000/math/blob/b790bbdb0c2c3b3e7108bb322547ea06adfc2cb6/research/gilbreath-cap-three-hidden-markov-critical-poisson-law.md) distinguishes two tapes with the same one- and two-letter laws. In fact, for any prescribed positive integer L and any r in (0,1), a finite hidden Markov tape with strictly positive hidden transition matrix can agree with fair IID on every contiguous word of length at most L while having zero-run rate exactly r. This is a model result, not a claim about primes or their gaps.

## The retained block census

Use a hidden L-bit register and emit its final bit. In the shift transition Q_a, the appended bit is fair except in the two states 0u and 1u for u=0^(L−1). From those states the append-zero probabilities are a and 1−a respectively. For each target u0 or u1 the incoming probabilities from 0u and 1u sum to one, so the uniform hidden law is stationary. For the pure shift the emitted L-word is literally the current stationary register, hence is uniform. For words of length n>L, the all-zero event has probability 2^(−L) a^(n−L).

Let J reset the whole register to independent uniform bits, and let P=(1−ε)Q_a+εJ. For a,ε in (0,1), P is strictly positive and has the same uniform stationary measure. Conditional on the full set of reset times inside any fixed observation block of length at most L, each segment starts with an independent uniform register and uses Q_a to make no more than L emissions. The initial segment also starts uniformly and independently of the future reset coins. Thus every segment has independent fair output, and the full length-L census is unchanged, even with resets.

## The missing global statistic

Let D keep the states emitting zero, U=Q_a D, and v be the row vector that takes value 2^(−L) on these states and zero elsewhere. The zero-emission matrix is T=(1−ε)U+ε 1v. For ε=0 the all-zero paths enter the zero register after L steps and then use the same loop of weight a, so ρ(U)=a. Spectral radius is continuous. Pick 0<a_-<r<a_+<1 and then ε>0 small enough; at a_- and a_+ the Perron roots of T still bracket r. Varying a gives exactly r with one and the same positive reset probability for both bracketing tapes.

The radius is also computable by a single monotone equation. For R>(1−ε)a the rank-one determinant lemma gives
```
1 = ε Σ_(n≥1) (1−ε)^(n−1) p_n / R^n,
p_n = 2^(−n)                       (n≤L)
    = 2^(−L) a^(n−L)               (n>L).
```
Indeed v U^(n−1) 1 is the stationary pure-shift probability of n zeros. The right side decreases strictly from infinity to zero on ((1−ε)a,∞), by the geometric tail, so its unique solution is the Perron root (the determinant lemma gives an eigenvalue and rules out all larger positive ones). The tail ratio is (1−ε)a/R, and the partial sum through L is finite. In particular the radius varies strictly with a while every calibration word of length ≤L stays unchanged.

## Consequence for the wall model

For any fixed erasure budget e, choose a wall in the record-increment criterion of the cited law with ΔL_k=ceil(b^k), b>1, and no too-short essential interval. Choose two tapes with r_-<1/b<r_+. The sum Σ ΔL_k k^e r^k converges for one tape and diverges for the other: robust survival has positive mass versus zero. The pair agrees *exactly* on the full L-word distribution, not only moments of it. Thus no fixed finite block test can establish the infinite threshold throughout this class. On actual consecutive primes one still needs a bound at growing window lengths, a separate arithmetic problem.

The reset is essential if applying the cited theorem as stated: a bare shift register is not a strictly positive hidden chain. The paired incoming rows are a local conservation switch, not a claim that longer words stay uniformly distributed.
