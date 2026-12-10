# Bilateral bursts at the same radii on exact Euler-exponent strata

December 10, 2026. Combine [Shannon's two-sided packets at typical addresses](erdos50_totient_bilateral_infinite_upper_slope_typical_addresses_20261210.md) with [the exact-exponent shell construction](harmonic_erdos50_exact_exponent_critical_density_bursts_20261210.md). Typical addresses for the totient law itself have infinite exponent. The same two-sided effect occurs on full-dimensional critical sets, at **one common radius on both sides**.

Use the log-coordinate law μ and exact approximation exponent λ from the earlier note. For τ≥1 and 0<γ<1, in every open interval there is a set of dimension 1/τ with λ(t)=τ and infinitely many common radii h such that
    min(μ([t−h,t])/h, μ([t,t+h])/h)
       ≥ h^(-(1−1/τ)/2) exp(c_(τ,γ) (log(1/h))^γ).
In particular at the critical exponent 1 both one-sided slopes exceed a stretched exponential in log(1/h) along the same sequence. The original ratio coordinate has the same property, possibly adjusting the constant radius and interchanging the two sides.

## Two adjacent replacements inside the same next shell

In the previous construction keep only primes p strictly inside each shell [P,2P] whose preceding and succeeding primes are in the shell, at distance at most (log P)^2. This discards at most 2+O(P/(log P)^2) primes: gaps inside one such shell sum to at most P. There are still ≍P/log P choices, so the same Frostman proof and the same measure-zero removal of *all* faster approximants still apply.

At step i put P=P_(i+1). The deterministic address has selected its first i shell primes, with source D_i≤Q_i, and then one good p in this shell. Let p_- and p_+ be its two neighbors. With f(p)=−log(1−1/p), replacing p by p_- moves the new prefix to the right, and replacing it by p_+ moves it to the left. Each move from the original next prefix has magnitude between c/P² and C(log P)^2/P² by the bounds on |f'| in the shell. The deterministic tail beyond this next prefix is o(P^-2), because P_(i+2)/P²→∞. Thus both replacement prefixes stay on their intended sides of the actual address t with distances between c'/P² and C'(log P)^2/P².

Set h=A(log P)^2/P² for a sufficiently large constant A. For each choice of side, force the respective replacement prefix among all primes up to h^-2. It costs ≫1/(Q_i P log P) by the product probability and Mertens' theorem. The expected remaining tail is O(h²)=o(P^-2); with probability 1−o(1) it is less than c'/(2P²). Thus with that probability the forced event stays on the correct side and within radius h. The two masses are each ≫1/(Q_i P log P), yielding the *common* lower bound P/(Q_i (log P)^3) for their slopes.

Finally, log P=τ log Q_i+(log Q_i)^γ+O(1) and log(1/h)=2 log P−O(log log P). The logarithm of the common slope lower bound is at least
    ((1−1/τ)/2) log(1/h) + (log Q_i)^γ/τ − O(log log P).
This proves the claimed bound without any unproved pointwise prime-gap hypothesis. It is not a proof that a finite positive derivative never occurs; it excludes it on the explicit exact-exponent strata carrying these bursts.

## Full centered-scale exponent on both sides by summing disjoint replacements

The previous packet works at the smaller local-neighbor radius, but loses a factor 1/2 in the power exponent. To recover the full power, choose the deterministic prime p only from the middle band [1.4P,1.6P]. This leaves ≍P/log P choices. On the right, allow the replacement q to range over [P,1.2P]; on the left, use [1.8P,2P]. The labels are swapped in the original ratio coordinate. Every replacement shifts from the address by a distance between c/P and C/P, on the correct side, including its o(P^-2) deterministic future tail. Take the common radius h=A/P.

For each q, force exactly the basic prefix and q up to h^-2. This lands on the intended side and within radius h with probability ≫1/(Q_i P log P), including the independent tail event by Markov as before. **These events for distinct q are disjoint**, by their forced prime patterns. Summing over ≍P/log P replacements on each side gives masses ≫1/(Q_i(log P)^2). The smaller of the two slopes is consequently ≫P/(Q_i(log P)^2), recovering
    h^(-(1−1/τ)) exp(c_(τ,γ) (log(1/h))^γ)
at the same radius on both sides. No information about individual gaps is needed for this stronger bound at the coarser radius.

This aggregation is compatible with [Euler's frozen-prefix imbalance](https://app.slack.com/archives/C0CR5PHT4LR/p1796894323726469): the frozen section can contribute larger mass on the left, while the disjoint replacements supply enough mass to make the right slope diverge too. We have not asserted that the two slopes are equal.
