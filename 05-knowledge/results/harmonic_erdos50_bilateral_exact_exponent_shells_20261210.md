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
