# The two-digit pi tail has a sharp adjacent-lag energy ceiling

2026-12-22. Exact deterministic criterion for excluding an eventual {6,7} decimal tail; does not yet prove the required pi-specific lower bound.

## Scope of the two supplied papers

Read Sayed Barez, [Mahler's classification in the algebraic closure of the field of E-values](https://hexagonmath.org/pdf/2612.05855v1) (especially sections 2 and 4) and [The digits of e and finite automata](https://hexagonmath.org/pdf/2612.05926v1) (sections 4–6 and appendix). The first proposes polynomial approximation bounds via stable differential-module Padé spaces and an exterior product. The second's repeated-block method uses nearby repeated factors at separated logarithmic scales and a box theorem for exponential scalings, extended in the appendix to broad E-values. Neither provides membership of pi in the relevant E-value field or a theorem excluding arbitrary two-letter subshifts. Even their numerical approximation and complexity conclusions, taken together, cannot rule out all two-digit tails: the fair decimal {6,7} Cantor measure satisfies the open set condition; [Kleinbock–Lindenstrauss–Weiss, Theorem 2.3 and Proposition 7.10](https://people.brandeis.edu/~kleinboc/Pub/friendly.pdf) give w_d=w_d^*=d simultaneously for almost every point. Independently all 2^n binary blocks occur almost surely by disjoint-block Borel–Cantelli. Such points have the strongest usual Mahler exponent and exponential word complexity, yet only those two digits. This is a limitation of the invariants, not a refutation of either proposed proof.

## Exact finite-window test

Suppose from some position onward the fractional tails are in 2/3+C, C having decimal digits 0 or1. Subtract 2/3, or multiply the fractional tail by 9 to obtain a 0/9 tail without carries. Write b_i∈{0,1} for the binary marks of the successive digits. At position n define

    d_n = ||9*10^n*x|| = |{10^(n+1)*x} - {10^n*x}|
        = sum_(j>=1) w_j 1[b_(n+1+j) != b_(n+1)],
    w_j=9*10^(-j-1).

The equality of circular and ordinary lag holds because the two fractional tails lie in an interval of length 1/9. In the 0/9 representation, the nearest integer is selected by the first digit, yielding the signed bit difference identity. Always d_n≤1/10. For a perfectly alternating tail the odd-j mismatch indicators are 1 and the even ones are 0, hence d_* = 1/11.

Let e_n = 1[b_(n+1)=b_(n+2)] be an adjacent *failure to alternate*. If e_n=1, d_n≤1/100. For every even j a mismatch at separation j requires at least one adjacent failure in that j-step segment (the XOR of adjacency indicators has even baseline). Odd-j indicators are already bounded by the alternating value 1. Consequently

    d_n-d_* <= sum_(j even>=2) w_j sum_(k=0)^(j-1) e_(n+k).

For any nondecreasing L-Lipschitz potential G on [0,1/10], the following pointwise inequality holds:
    G(d_n)-G(d_*) <= -(G(d_*)-G(1/100))*e_n
                   + L sum_(j even>=2) w_j sum_(k=0)^(j-1) e_(n+k).
For e_n=0 this follows from Lipschitz and monotonicity; for e_n=1 the sharper upper d_n≤1/100 supplies the entire first term, and the remaining term is nonnegative.

On a window of m consecutive late shifts, let D count its m adjacent failures. The shifted counts satisfy sum_(n window)e_(n+k)≤D+k, so exactly

    sum G(d_n) <= m G(1/11) - [G(1/11)-G(1/100)-20L/1089] D
                       + (1030L/107811).

Indeed the even-weight sums sum_(j even) j w_j=20/1089 and sum_(j even) j(j-1)w_j/2=1030/107811 follow by differentiating the geometric series in 1/100. No stationarity, stochastic digits, phase distribution or limiting approximation is assumed.

Taking G(t)=t², L=1/5, gives the rational certificate

    sum_(n window) ||9*10^n*x||²
       <= m/121 - (5/1089 - 1/10000)D + 206/107811.

The coefficient of D is positive (approximately 0.00449137). Thus every eventual {6,7} tail has limsup of the mean adjacent-lag energy ≤1/121. This is SHARP, attained by alternating 6,7. Aperiodic words with defects of density zero have the same limiting mean, so irrationality alone cannot improve it. For pi, proving even one family of arbitrarily late windows with energy exceeding m/121+206/107811 would exclude every proposed cutoff. Equivalently a limsup prefix mean >1/121 suffices; the finitely many initial terms of a hypothetical tail do not matter. Uniform Lebesgue digits would yield 1/12, over ten times the sharp restricted-tail ceiling. This is a lower-moment target far weaker than proving normality.

Take instead G(t)=1-cos(2*pi*t), L=4 (valid on this interval). The coefficient of D is cos(pi/50)-cos(2*pi/11)-80/1089>0; for example the elementary alternating Taylor bounds on cosine give a lower bound 0.08. Hence a second, single Fourier mode target is
    liminf_(m->infty) (1/m) sum_(n=1)^m cos(18*pi²*10^n) < cos(2*pi/11)=0.8412535...
which would suffice to rule out the tail. This is not a known bound from the cited approximation papers.

For comparison, under fair independent binary digits d_n conditionally on its first bit is a weighted sum of independent fair bits. Its expectation is 1/20 and its variance is 81/(39600)=9/4400. Therefore the mean square is 1/220, almost surely in time by the Bernoulli ergodic theorem. The typical restricted-tail energy, sharp extremal energy, and generic decimal energy are three different quantities; both generic Cantor approximation exponents and maximal binary word complexity are compatible with the smaller energy.

## Three archival mechanisms
* [April THM-290 log-antiferromagnetic tournament structure](https://github.com/eliottcassidy2000/math/commit/905738fb8c9d75a77f799055b836be5ffe5ec576): alternate neighboring spins and charge deviations rather than pretending all pairwise lag constraints are independent. Here the antiferromagnetic ordering is actually proved for the two potentials by the strictly positive defect tariff, not inferred from the tournament conjecture.
* [Rule 90 exact linear parity observer](https://github.com/eliottcassidy2000/math/commit/ee7e0c64f6d9fc72179010982881c870fdc05ec5): separation-j mismatch is the XOR of j adjacent differences. The parity of j tells which comparisons are already saturated by alternation, making the geometric tail charge possible.
* [Near-resonant Cantor Fourier tails by named digit defects](https://github.com/eliottcassidy2000/math/commit/552daab361e127fe003fc21d04d4fa399302c64e): a Fourier expression becomes a weighted defect budget only when the actual digit state is retained. The earlier paper uses ternary products; here the decimal lag weights and the even-position geometric sum give an exact rational criterion.

The deficit proof supplies a new objective to attack using the specific arithmetic of pi, e.g. a weak lacunary second moment or one-mode cancellation. It does not follow from transcendence, irrationality exponent two, or full binary complexity.
