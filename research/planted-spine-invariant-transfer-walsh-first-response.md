# Planted-spine signed response and the hidden sign of a squared wedge

Let U_n be the uniform labelled tournament law, and P_n the law obtained by choosing a uniformly random permutation and forcing its n−1 consecutive arcs forward, leaving other arcs fair. Equivalently for relabelling-invariant observations, P_n is any one fixed planted Hamilton spine. Put Z_n=W/sqrt((n)_3/2) for the signed wedge sum W=4(C_3−E C_3).

The [Hamilton Walsh expansion](https://github.com/eliottcassidy2000/each-problem/commit/9f0a68ce37f30c084df1978ad75c44dbb35dec38) gives
```
dP_n/dU_n = H/E H = 1 + sqrt(2/n) sqrt((n−2)/(n−1)) Z_n + O_L2(1/n).
```
The likelihood identity counts the permutations which are Hamilton paths in the realized board. The score-normalization factor follows from the exact coefficient 2/(n)_2 of W. In particular Z_n tends to a standard normal Z and has exact second moment one.

## Signed response for arbitrary joint weak limits

Suppose (Z_n,T_n) under U_n converges in distribution to (Z,T), for any fixed-dimensional observation T_n. For every bounded continuous test f, multiplying by the likelihood gives
```
sqrt(n) (E_P f(T_n)−E_U f(T_n)) -> sqrt(2) E[Z f(T)].
```
The approximation error is O(||f||∞/sqrt(n)); uniform integrability of Z_n follows from its bounded second moment. The same conclusion holds for indicator tests with null limiting boundary. Thus an even Hermite residual, or any finite collection of even Hermite residuals, has zero leading response in every fixed finite binning whose boundaries have zero limiting mass. Apply, for instance, to the [fixed-order Hermite length contrasts](https://github.com/eliottcassidy2000/math/blob/5e0cf4e1213abb5626960fe0305595b360095bdf/research/odd-cycle-walsh-hermite-length-hierarchy.md). This does not assert zero response uniformly over n-dependent tests.

## Exact squares retain the sign at n=3 mod 4

Indeed W=4C_3−binom(n,3), so every W lies in one residue class mod 4. If n=3 mod 4 then binom(n,3) is odd: in n(n−1)(n−2)/6 the factor n−1 contains exactly one factor of 2. The two possible roots of W² have opposite odd residues modulo 4. The allowed residue determines the sign exactly, and therefore the integer statistic W² determines the whole signed W on this subsequence. This remains true of a centered or normalized square when observed without rounding.

Consequently exact W² on this subsequence achieves the same TV as W, namely 1/sqrt(pi n)+o(n^(-1/2)). For the latter assertion, conditional expectation on W leaves the leading likelihood term unchanged and can alter its L1 distance from one by at most O(1/n) from the displayed approximation. The asymptotic follows from E|Z|=sqrt(2/pi). Hence a fixed finite even read can have zero first-order response at the same time that the exact squared read has the full leading signal. The difference is the lattice, not a failure of the Gaussian or Hermite limits.

These results concern invariant observations and the randomly relabelled planted law. Comparing the raw, named edges of a fixed planted spine with uniform edges is a different experiment.