# Exact defect fronts for the Rule 30 staircase family

The [sharp single-zero guard](https://github.com/eliottcassidy2000/math/blob/02dc4a2216901c99bc578c8bbb58ba1bd154c879/research/rule30-transparent-appends-sharp-single-zero-guard.md) proves both staircase families share the single seed's stationary center. In fact their *entire row differences* have a closed form. Write X_t for the single-seed row, Y_(k,t) for the row from {0,2,...,2k}, and Z_(k,t) for the row from that staircase plus 2k+1. All sets of sites below are absolute positions.

For k≥1 the differing sites between X_t and Y_(k,t) are:
- Even t: {t+2,t+4,...,t+2k}.
- Odd t: {t,t+2k} ∪ {t+1,t+3,...,t+2k−1}.

Between X_t and Z_(k,t) add site t+2k+1 at even t; at odd t replace the terminal site t+2k by t+2k+1. The k=0 domino case has differences {t+1} at even t and {t,t+1} at odd t. This gives the exact finite Hamming counts k (even) and k+2 (odd) for Y at k≥1, and k+1 (even) and k+2 (odd) for Z at k≥1.

The proof telescopes XOR differences of successive **actual** staircase rows, not a superposition rule for Rule 30. At even t each spaced append contributes one live discrepancy at t+2j. At odd t the j-th spaced append contributes the interval [t+2j−2,t+2j]. These adjacent intervals overlap at exactly their endpoints, so every shared endpoint cancels, leaving the two outer endpoints and every internal odd-offset site. The final domino discrepancy at odd time is {t+2k,t+2k+1}, which cancels the old far endpoint and adds the new one. At even time it simply contributes the new site.

Let k grow without bound. By finite propagation the limit is the step seed with ones at nonnegative even sites. At every time its full row is exactly the original finite triangle followed by an alternating right half-line; the two agree at all sites strictly left of t, and at t itself when t is even. Its right tail is actually the *same stationary alternating phase for all t*: beyond t the surviving relative offsets are even at even times and odd at odd times, so the absolute ones are always on even sites. The interface correction at its moving boundary is a single toggle at site t exactly at odd times. This recovers the same stationary center while separating the part of the spacetime that comes only from the fixed alternating background.

No claim is made that every transparent seed belongs to these families, or that this formula already controls the center diagonal. The exact cancellation is on the marked append chain.
