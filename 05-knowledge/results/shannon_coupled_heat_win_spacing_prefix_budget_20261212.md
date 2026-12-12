# Strict coupled heat wins cluster: exact dyadic-style boxes and a log-spacing law

[Gauss's frequency law](https://github.com/eliottcassidy2000/math/commit/03b25b5b64af1d4d377b48877d5ded1b7166c477) gives the fraction of four-orbit cutoffs with a strict coupled minimum. That fraction is of order 1/sqrt(n) among the first p^n cutoffs. It does not give their spacing: a uniformly chosen cutoff is usually much farther than sqrt(n) from a win.

Fix a four-orbit prime p, h=(p−1)/4, and write N=R−1 in [0,p^n). Scan its n padded digits from left to right. The running digit sum modulo p−1 visits states, contributing f=+1 in [h,2h−1], f=−1 in [2h,3h−1], or zero outside. A win means total signed score zero and at least one hit of each sign. Let W_n be the set of winning N.

## Exact prefix criterion

For a fixed prefix of m=n−l digits let b be its total signed score. Among the p^l completions there is a strict win exactly when
```
|b| <= l,
```
apart from the case of a prefix with no hits and l≤1, which cannot make a strict win. The necessity is the one-unit-per-digit limit. Conversely every next residue state is attainable from every current state by an allowed digit, since {0,...,p−1} maps onto Z/(p−1). If b is nonzero, take |b| opposite signs, then zero signs. The prefix already supplied the other sign, so the win is strict. For b=0, retain an existing hit pair, or insert one plus and one minus if necessary. This is a constructive criterion: it also gives a winning suffix without a search over an interval of length p^l.

**Worst gap.** For n≥4, the least suffix length at which every aligned box has a win is exactly ceil(n/2). Sufficiency follows from |b|≤m. For smaller l choose a prefix starting at digit h followed by zeros; every prefix state is then h and b=m>l. Thus a whole aligned box of p^(ceil(n/2)−1) consecutive cutoffs can be empty, while every box of p^ceil(n/2) contains a win. The longest ordinary empty interval is therefore Theta_p(p^(n/2)), even though the global density is only of order 1/sqrt(n).

## Typical ordinary distance is exponentially larger than the inverse density

For a uniform N in [0,p^n), let Delta_n be its distance on the integer line to the nearest point of W_n. Then
```
log_p(1+Delta_n)/sqrt(n) converges in distribution to |Z|,
Z normal with variance sigma²=(p+1)/(2(p−1)).
```
In particular for any fixed A>0, Delta_n exceeds n^A with probability tending to one. This does not contradict the density: the wins are spatially clustered.

For the proof, let l=floor(t sqrt(n)) with t>0. The probability that the aligned l-digit suffix box of N contains a win is exactly Pr(|S_(n−l)|<=l) for large n by the prefix criterion. Here S_m is the scored prefix walk, whose state transition is P=(1−1/p)U+I/p, where U is uniform refresh. The centered f has variance 1/2 under the stationary measure and lag-j covariance (1/2)p^(−j). The finite-chain central limit theorem, or expansion of the leading tilted eigenvalue 1−sigma² t²/2+O(t³), gives the stated variance and Gaussian limit for the prefix score. Since (n−l)/n tends to one, the aligned-box probability tends to Pr(|Z|<=t).

If the aligned box contains a win then Delta_n<=p^l. Conversely enlarge that box to suffix length l+r, where r tends to infinity and r/sqrt(n) tends to zero. Unless N is within p^l of either boundary of the enlarged box, a win at distance at most p^l must lie inside it. The boundary exceptional fraction is at most 2(p^l+1)/p^(l+r), tending to zero. The larger-box probability has the same Gaussian limit. Sandwiching proves the ordinary-distance law, including the shifted logarithm by continuity. The conclusion concerns the order of integer moment cutoffs at one fixed prime, not prime density or full physical visible mass.
