# Which locked zero phases and multipliers can a positive-mass clock realize?

The [mixed-phase compression theorem](https://github.com/eliottcassidy2000/math/blob/62e48b632317004453aa213d0bed2028979b681b/research/cauchy-tournament-clock-mixed-phase-dark-pole-compression.md) distinguishes a finite-order oscillation from the branch where the entire solution repeats up to a scalar. Here is an inverse theorem for that latter branch. Fix p≥2 and any λ>0, and ask for positive p-periodic masses with a real solution of

    x_(j+1) + x_(j−1) = (2−λ m_j)x_j,
    x_(j+p) = μ x_j,

normalized by x_0=0 and x_1=1. Prescribe its **exact** set of zero phases S containing 0. A nonzero solution cannot have consecutive zeros, including across the seam. Conversely every nonempty cyclically nonadjacent S is possible. The following table gives **all** possible signed multipliers μ, not only parabolic examples.

Let k=|S|, let ℓ_i≥2 be the successive cyclic gap lengths, let ε=(−1)^k, and put R=∏(ℓ_i−1).

| Zero-gap pattern | Possible μ |
|---|---|
| Every gap has length 2 | only ε |
| Exactly one gap has length 3 and all others length 2 | sign ε with 1/2<abs(μ)<2; opposite sign with any positive abs(μ) |
| A gap has length at least 4, or at least two gaps have length 3 | either sign and any positive abs(μ) |

More precisely, if the solution is required to keep a single sign in each open gap, only sign ε is possible. Its absolute multiplier ranges over the strict interval (1/R,R) if R>1, and equals 1 otherwise. The clock can be chosen to have exact least period p.

## Local gap transfer

At a zero, the next value is the negative of the previous one, independent of the mass there. Within a gap, prescribe nonzero values and solve for the mass; positivity is exactly (x_(j−1)+x_(j+1))/x_j<2. A same-sign gap therefore has a strictly concave sequence of magnitudes between its two zero ends. For a gap of length ℓ≥3, the ratio of last to first magnitudes is strictly between 1/(ℓ−1) and ℓ−1: concavity gives the upper bound by drawing the line from the left zero to the last nonzero site, and reversing gives the lower bound. Both endpoints can be approached by a linear ramp, made strictly concave by adding an arbitrarily small concave quadratic vanishing at the zeros. Convex interpolation after normalizing the first nonzero magnitude to one gives every ratio in between. For ℓ=2 the ratio is exactly one.

If a gap has one or more internal sign changes, the endpoint magnitude ratio instead can be **any positive real number**. On each constant-sign run pick a strictly concave positive profile with all values between 1 and 3/2 (a constant plus a small concave quadratic suffices). Multiply each run by an arbitrary positive scale. At an interior site of the run strict concavity proves mass positivity; at an end of a run the opposite-sign neighbor contributes negatively, and its at most one same-sign neighbor has magnitude less than twice its own. This works even for runs of length one. Scale the first and last runs independently to realize the specified ratio. The only restriction on the number of sign changes in a gap is the obvious capacity ℓ−2.

## Gluing and completeness

The first entry of the next gap is the negative of the last entry of the current gap. Thus the signed multiplier is (−1)^(k+c) times the product of the magnitude ratios, where c is the total number of internal sign changes. With c=0 the product ranges exactly as stated. With c>0 one gap has a free positive ratio, so the product has no restriction. The total sign-change capacity is Σ(ℓ_i−2): capacity zero forces c=0; capacity one adds only the opposite sign; capacity at least two allows a choice c=1 or 2. This proves the entire table. Values in successive periods are scaled by μ, so the masses are periodic, including the freely chosen masses at zeros. Give one zero site a mass distinct from all other sites (and use distinct values at the other zeros if necessary) to ensure exact least period p.

For example p=5 and S={0,2} have gaps 2,3. At λ=1 the masses (2,3,6,9/4,5) give x=(0,1,0,−1,4,0,−4,0,4,−16,0,…) and μ=−4. The period trace is μ+1/μ=−17/4. The positive multiplier +4 is impossible for this **same** zero profile, even though its negative is allowed. This is a constructive locked pole, not a finite-order phase alias and not a claim that other poles are absent. A finite mark bank in these phases ending on a zero inherits this one pole. Exact integer scaled-profile replay checks the single-sign-change construction for 226 nonalternating zero profiles with p≤12.

Three reusable distinctions: [period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) keeps the signed multiplier rather than a period label; [shared-witness gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) keeps the matching first and last magnitudes, not just independent local masses; [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) separates each strict inequality from closure across the actual seam. This models the periodic clock only, not global Frobenius descent.
