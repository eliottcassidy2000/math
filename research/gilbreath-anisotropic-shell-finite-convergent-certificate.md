# A finite convergent certificate for anisotropic shell counts

The [LCM sufficient condition](https://github.com/eliottcassidy2000/abstract-structures/blob/14a54b2b2ccf5186160a8f959a1abe1a50c18671/abstract-concepts/gilbreath-anisotropic-shell-register-gcd-saving.md) applies uniformly in two growing exponent moduli. An instance can instead use the *actual* convergents of its rescaled rotation, without an irrationality exponent. This is useful when the worst Diophantine constant of the rescaled ratio overprices a given shell.

Write β=(m_1/m_2) log p/log r. After the first-exponent positivity cut, the interior shell count is a visit count of N consecutive steps of this rotation to an interval of length w=h/(m_2 log r), for 0<w<1. For any convergent denominator Q≤N, uniformly in offset and interval placement,
```
|visits − Nw| ≤ C (N/Q + wQ + 1)
```
with absolute C. Consequently it suffices that there be a convergent Q with wQ→∞ and Q=o(N). The error relative to Nw is O(1/(wQ)+Q/N+1/(Nw)); for physical exponent shells add the endpoint terms from the original cut. No constant is uniform over omitted endpoint contributions unless their number is negligible relative to Nw.

Proof: decompose the N steps into full consecutive Q-blocks and a final remainder. A translated full block differs in count from Qw by an absolute constant, since the Q rotation points are within 1/Q of the rational Q-grid from its convergent. For the remainder of fewer than Q steps, the best-approximation property gives separation at least 1/(2Q) between its points (use the preceding convergent's error for all nonzero differences <Q). It visits the interval at most 2Qw+1 times, so its discrepancy is O(wQ+1). Sum the bounds. One can minimize the displayed error over the actual denominators. This does not claim a necessary condition: multiple blocks may yield finer coverage than a single convergent certificate. It concerns fixed logarithmic shell counts, not prime-run occurrence.
