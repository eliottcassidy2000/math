# An inverse branch split spends a precise rank budget

The [fifth inverse split at the 0110 seam](https://github.com/eliottcassidy2000/math/blob/ca0382c2dfb1df4266aa45ffc4aaf2a9744f877a/research/collatz-0110-fifth-inverse-split-sharp-gap-period.md) is an exact pair trajectory, not yet a claim that the two sites are adjacent. The split itself gives an exact necessary rank test for any attempt to use it as a gap.

Let m be an odd cycle minimum and let x<y be two first-band sites with g=y−x. Suppose both have named predecessors in the first band and those predecessors use different accelerated branches. The range of the one-halving in-band branch is above (3m+1)/2; the two-halving range is below it. Thus the predecessor of x is p=(4x−1)/3 and the predecessor of y is q=(2y−1)/3. Also q<p, since x≥m and y<2m. Eliminating x and y gives the exact identities

    3(p−q)+4g = 2y,
    4g−4 = 6(q−m)+3(2m−1−p).

If A is the number of odd cycle sites in the first band below q, and B the number above p, then A≤(q−m)/2 and B≤(2m−1−p)/2, by odd spacing. Consequently

    12A+6B ≤ 4g−4.

In particular, in a band with N occupied sites, the open interval (q,p) contains at least N−2−floor((2g−2)/3) actual occupied sites. If q and p are claimed to be a genuine adjacent gap, it is necessary that N≤floor((2g+4)/3). At the minimum 0110 split the two fourth predecessors differ by 4096, so its fifth predecessors cannot be adjacent in any first band with more than 2732 occupied odd sites. This rules out using that same pair as a gap across the inverse split, not using the pair as two unrelated occupied sites.

There is also a pointwise rank transport test: any in-band successor of a site strictly between q and p must lie outside (x,y). On branch 1 its successor exceeds y; on branch 2 its successor is below x. Thus a real comparison that reverses at the cut comes with a specific almost-full forbidden predecessor interval. This gives the next marked seam compiler a rank and occupancy constraint, rather than counting a legal residue as proof of adjacency.
