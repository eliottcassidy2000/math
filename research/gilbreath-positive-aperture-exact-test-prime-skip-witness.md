# The positive Gilbreath aperture can survive a failed driver inequality

The [exact last-defect witness](https://github.com/eliottcassidy2000/math/commit/b7738e9cd7d46477a7d9d87aaeadd12d81f34345) gives the converse to the [upper-only fold certificate](https://github.com/eliottcassidy2000/math/commit/334a33db99667861fe35cf8c0c80e62a15134687) when the aperture includes the zero gap. The **strictly increasing** aperture has a different exact test.

For any finite nonnegative integral driver, put S=sum b_i. If there is a reverse inequality violation, let j be the last and R=sum_(i>j)b_i. Euler's rightmost bad half-gap in [0,S+1] is w=S−2R−2. Consequently for any integer L≥1 the entire truncated aperture [L,S+1] is safe exactly when either there is no violation or w<L (an empty aperture is vacuous). In particular the **whole positive** aperture [1,S+1] is safe despite a violation exactly when:

    all drivers before j are zero, b_j=R+2, and the suffix after j is reverse-complete.

Indeed w=(sum_(i<j)b_i)+(b_j−R−2), a sum of nonnegative integers, so w<1 is precisely their simultaneous vanishing. Then the unique bad point in the closed aperture is h=0, already eliminated by requiring the next label to be strictly larger. No residue read is needed to eliminate it. This is a genuine boundary distinction, not a different sufficient envelope.

## Actual prime labels: failure after a safe skip

Start with the true prefix through 29. Its half-gap right diagonal is

    D=(3,1,0,0,0,0,0,1), S=5.

Instead of appending the next prime 31, append the later prime 37. Its half-gap is 4 and the exact new diagonal is

    E=(4,1,0,0,0,0,0,0,1).

The new leading apex stays 1. But E fails the reverse inequality at its first driver: 4>1+2. Its whole positive aperture still works: every odd appended label *strictly above 37* up through 51 gives leading apex 1, and 53 gives 3. Appending 37 itself (a duplicate) gives 3, exactly Euler's named height-3 witness with w=0. Thus even all-prime labels and a valid leading apex do not make reverse completeness inductively invariant once a historical prime is skipped. This is not a counterexample on consecutive prime prefixes.

For the specific operation "take a genuine prefix through q and skip its next true prime, appending a later prime inside the complete aperture", q=29 is the first such failure. The preceding prefixes and their only nonconsecutive-prime candidates in range are: q=3,5,7 none; q=11:17,19; q=13:19; q=17:23; q=19 none; q=23:31. Direct application of the fold to each gives a reverse-complete new driver. At q=29 the aperture ends at 41; another skip to 41 does not fail. This finite minimality says nothing about the first failure for a genuine consecutive-prime prefix.

This separates a genuinely bad fold for increasing labels from a boundary number that was never admissible. It answers the sharper version of the [earliest-residue question](https://github.com/eliottcassidy2000/math/commit/a2a5afa9f5e40fb4a35f608bae93ebb9c66a01c1): sometimes the geometric lower cutoff rejects the named witness before one considers its residue, even though an upper-endpoint certificate alone cannot do so.
