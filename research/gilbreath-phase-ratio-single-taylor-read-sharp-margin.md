# One Taylor coefficient detects the first phase-ratio discrepancy, with a sharp margin

Fix either nonzero bias and write u=|ρ|. Take any two distinct phase-ratio ledgers, finite or infinite. Let r be the least site where the reduced native ledgers differ, and let L be the analytic logarithm of the ratio-of-ratios normalized by L(0)=0.

**The first nonzero coefficient of L has degree exactly 2^r.** Its least possible absolute value over all such pairs is
```
r=0:  u;
r≥1:  min(u^(2^r), u−u², u^(2^(r−1))−u^(2^r)).
```
In particular for large r at fixed bias the exact margin is u^(2^r). One read achieves the sharp worst-case scale, replacing the [four-probe precision bound](https://github.com/eliottcassidy2000/math/blob/fd49e292bd37d2177d9e44c39b84f3c52770f4f3/research/gilbreath-four-probe-phase-ledger-precision.md). The result exploits that the compared ledgers are physically realizable; it is not a moment claim for arbitrary signed collections of four amplitudes.

## Why the potential four labels reduce to two

In each ordered pair, take the difference of the two occupied prefix counts. At entrance to any site with difference zero, there can be no visible label (both bits equal), or one visible label (one bit set). At entrance with nonzero difference, each bit is read directly from presence of a label on its own side: if both bits are set, their unequal ranks prevent cancellation.

For two ledgers with common prefix, their occupied-count differences agree throughout that prefix. This follows inductively, because an invisible site at zero difference leaves difference zero, and in every other case the ledger determines the change. More precisely, whenever the common difference is nonzero, the two labeled comparisons have exactly the same pair of absolute prefix counts. Indeed the last departure from difference zero has one visible label, giving the common incoming rank of both addresses. All later bits, until a return, are forced by the ledger. Apply the dichotomy at site r:
- At difference zero, each ledger contributes at most one signed factor. Comparing the two ledgers gives at most a difference or sum of two amplitudes of ranks between 0 and r.
- At nonzero difference, the two available labels are the same two distinct ranks for both ledgers. For each rank the difference of presence indicators is −1, 0, or +1. Again only two distinct amplitudes can occur.

For negative bias the rank-zero amplitude has its sign reversed; no other change is relevant to this first coefficient. Earlier sites cancel exactly. Later sites start strictly above 2^r. Thus the coefficient is a single signed nonzero amplitude, a signed double amplitude, a sum of two, or a difference of two distinct amplitudes. None can vanish.

## Exact optimization and witnesses

Write t_j=u^(2^j). A single amplitude is at least t_r. The smallest difference of distinct amplitudes is an adjacent gap. The gaps t_j−t_(j+1)=t_j(1−t_j) have minimum over 0≤j≤r−1 at an endpoint, since x(1−x) is concave and the t_j are decreasing. This gives the displayed lower bound, with r=0 immediate.

For t_r, compare the identity ledger with a ledger having equal all-ones prefixes of length r and one set bit on just one side at r. For an adjacent gap t_j−t_(j+1), use two neutral prefixes of length r, of common weights j and j+1 respectively. Give each comparison a single bit on one side at r, choosing sides so that the two Taylor coefficients have the same sign (reverse the side involving rank zero for negative bias when necessary). All prior sites remain invisible, giving exactly the prescribed gap. After r all witness bits may be zero. The adjacent gap at r−1 is eventually larger than t_r, while u−u² is fixed, proving the eventual exact margin.

One can therefore reconstruct the next **admissible** reduced site from the degree-2^r coefficient once lower sites are known, with half the displayed gap as a sufficient calibrated error tolerance. This does not reconstruct a representative's invisible positional choices or constrain point collisions.

Archive links: the [Ferrers block count](https://github.com/eliottcassidy2000/math/blob/93dfdceb0b68fc8b4d8d87f47360900e3a1432e9/research/gilbreath-phase-ratio-exact-positive-bias-ferrers-equivalence.md) says which addresses are hidden at zero difference; the [Golay centroid orbit mark](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) suggests keeping a named departure instead of only its quotient count; the [Collatz first-hit carry ledger](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) suggests preserving the first marked exit and not confusing it with a later return. In the actual calculation the first departure pins both absolute ranks while the difference is nonzero.
