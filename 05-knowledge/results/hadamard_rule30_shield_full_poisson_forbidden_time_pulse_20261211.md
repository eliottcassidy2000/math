# A forbidden time pulse gives the full Poisson law for first-column Rule 30 ambiguity

This closes the finite-lag gap in the [near-Poisson estimate](https://github.com/eliottcassidy2000/math/commit/bec911fda4965732a288ac91856ce0a6466c2212). On fair independent inputs let A_w(r) be the [first-column ambiguity](https://github.com/eliottcassidy2000/math/commit/e541769c579315bc5ce7db7589aa3df94a357391), with probability 2^(−w). For a count over n consecutive endpoints put lambda=n2^(−w). Its total variation distance from Poisson(lambda) is

    O(min(1,lambda) [w 2^(−w) + log(w+2)/sqrt(w)]).

In particular it converges to the advertised Poisson law on the rare scale. No limit over finitely verified strips is needed.

## The pulse that breaks every strip width

Condition on the left zero column event A_w(r). At separation s>=2, the right part of the strip has s independent fair initial cells, and the w−1 time driver bits at r−1 are independent fair, by the triangular pivot argument. Stop paths that fail to keep the time column r+s identically zero. For an accepted path reverse the spatial comparison, defining F_j(t)=B_t(r+s−j). We know F_0=0, and write a=F_1 for the penultimate time word. The Rule 30 recurrence solved for its leftmost input gives

    F_(j+2)(t) = F_j(t+1) XOR (F_(j+1)(t) OR F_j(t)).

This recovers all successive columns on a shortening time window, including the left zero boundary F_s and eventually its driver F_(s+1). If a contains 10^s, restart time at that pulse. On the one-sided infinite input a=(1,0,0,...) every F_j for j>=1 is exactly that same pulse: the time shift kills it, and OR preserves it. A length-(s+1) crop already suffices to compute F_s at the pulse by the displayed recurrence. Thus an actual pulse inside the observed window forces F_s=1 there, contradicting the left boundary. The penultimate time word avoids 10^s.

For w>=s+1, the word a determines all initial strip bits and all but at most s driver bits by the same reverse recursion (each new column loses at most one final sample). Each a therefore has at most 2^s extensions into accepted input/driver assignments. Partitioning a into disjoint blocks of length s+1 bounds the number of pulse-free words by

    2^w (1−2^(−s−1))^floor(w/(s+1)).

Divide by the original sample count 2^(s+w−1) to conclude

    Pr(A_w(r+s) | A_w(r))
        <= 2 (1−2^(−s−1))^floor(w/(s+1)).

Every fixed-shift conditional probability tends to zero. This is a uniform structural explanation of why no finite strip retains full branching.

## Conversion to the rare-event law

The inputs are disjoint at shifts at least 2w. Odd shifts are exactly independent. At an even shift s<2w the fresh-pivot bound is 2^(−s/2), since that many gate pivots lie to the right of r. Apply the [local-dependence Poisson bound of Arratia–Goldstein–Gordon](https://doi.org/10.1214/aop/1176991491) with radius 2w−1. Product means and odd shifts cost O(lambda w 2^(−w)). For even shifts up to M=floor(log_2 w−2log_2 log w−C), the pulse bound adds O(lambda M w^(−2)), choosing the absolute constant C sufficiently large. For the remaining shifts the fresh-pivot geometric sum adds O(lambda 2^(−M/2))=O(lambda log w/sqrt w). The usual factor min(1,1/lambda) gives the stated error.

The proof concerns first-column ambiguity only. A full shield policy has multiple coupled outputs and a different retreat observable.


## Shorter pulse and a near-linear error bound

The dependency length of F_j(t) in the reverse formula is at most floor((j−1)/2) forward time steps for j>=1: the shifted term skips two columns and the unshifted terms skip one or two. Therefore the exact same witness forbids the shorter word 10^h, where h=floor((s−1)/2). At an even separation s=2j the forbidden word has length j, not 2j+1.

There is no further factor j in the cost of avoiding this word in a fair time string. It is unbordered, so two occurrences at distance less than j are incompatible, whereas disjoint occurrences are independent. In a block of 3*2^j fair bits the expected number of occurrences is at least 2, and the variance is at most the mean; the second-moment inequality bounds the probability of any occurrence below by 2/3. Use independent blocks. Even with the same conservative loss of s driver bits in reconstruction, the conditional overlap is therefore at most C exp(−c w/2^j) for s=2j<=w−1, with absolute constants C,c>0.

Take 2^j<=w/(C' log w) in this exponential bound, with C' large. The remaining fresh-pivot geometric sum is O(log w/w), not O(log w/sqrt w). Thus the initial total-variation bound improves to

    O(min(1,lambda) [w 2^(−w) + log(w+2)/w]).

This also explains why lag four has a polynomial instead of exponential resonance: its forbidden penultimate word is 10, so every surviving time word is monotone.
