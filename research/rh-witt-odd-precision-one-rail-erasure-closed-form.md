# Odd-precision Witt erasure: a midpoint formula, not a matching search

[Euler's erasure theorem](https://github.com/eliottcassidy2000/math/blob/5eeb35a426468f6117aa5212c44f8c32128b3389/research/rh-witt-rail-erasure-resilience-and-one-rail-matching.md) reduces the remaining odd-precision, one-rail problem to bipartite matching after choosing the smallest surviving high tap. For the full consecutive tap bank, the matching can be built explicitly and the remaining optimization is an exact midpoint calculation.

Fix odd precision k=2a+1≥3, M=p^(a+1), H=floor(D/M), and R=D−HM. All taps are the positive multiples of p up to D. High taps are the jM, 1≤j≤H. Write w(i)=min(k,v_p(i)). A conflict means i+i'≤D and w(i)+w(i')>k.

**Theorem.** There is an optimum one-rail bank that keeps every low tap. Among the high indices j it needs to consider only

    S = {1≤j≤H : p does not divide j}
        union {H if p divides H and p^max(1,k+1−w(HM)) > R}.

The minimum deletion count is zero if H=0. Otherwise put

    t = ceil(H/2) + [H even and p divides H/2],
    δ = [p divides H and p^max(1,k+1−w(HM)) > R].

Then the exact number of deletions is

    E(1) = t−1 + floor(H/p) − floor(t/p) − δ [H>t].

At k=1 there are no low taps and the answer instead is max(0,floor((H−1)/2)). In particular for fixed p and odd k≥3 the deletion density among the H high positions is (1+1/p)/2 up to an O(1) term, smaller than the nearly-one density at even precision.

## The swap that keeps all lows

A high of ordinary valuation a+1 is harmless to every low, since low valuations are at most a. Every deeper high jM with j<H conflicts with the low tap

    (H−j−1)M + p^a.

It has exact valuation a, and its degree sum with jM is (H−1)M+p^a≤D. These matching lows are distinct. The last high HM, when deeper, has a low neighbor exactly when p^e≤R with e=max(1,k+1−w(HM))≤a. If the last is dangerous and R<p^a, its least low neighbor p^e has valuation e<a and is distinct from all the previous partners. If the last is dangerous and R≥p^a, use the shifted partners (H−j)M+p^a for the entire set of deeper highs, including HM. Thus every high having a low neighbor can be matched injectively into conflicting lows.

In any independent bank, remove each dangerous high it keeps and insert its matched low. That low was not already selected, and after the removals every remaining high is harmless to every low. The swaps preserve cardinality, and then one may add any missing lows for free. The candidate set S follows. This argument is about tap counts (unweighted deletion), not minimizing total rail length or weighted deletion.

## The midpoint

Given smallest surviving high index j∈S, all other surviving high indices may be taken from S above max(j,H−j). That full suffix is independent because any two of its members sum to more than H. The optimum therefore minimizes max(j,H−j) over S. For odd H at least one of the two central consecutive integers is not divisible by p; the minimizing value is ceil(H/2). For even H its exact midpoint is available unless divisible by p, and in that exceptional case an adjacent integer is available. These are precisely the stated values of t. An optimum keeps one anchor and every member of S above t. Counting that suffix gives the displayed formula.

For example p=2,k=3,D=80 has M=4, H=20, t=11 and δ=1. The retained highs have indices 11 (anchor), 13,15,17,19,20, so fourteen high taps are deleted and no low tap is deleted. Compared with the [closed-form rail count](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md), the short odd dyadic color exception and the long odd deletion density are different phenomena. An independent implementation of the earlier matching formula agrees for 6,020 choices of cutoff, prime, and odd precision.
