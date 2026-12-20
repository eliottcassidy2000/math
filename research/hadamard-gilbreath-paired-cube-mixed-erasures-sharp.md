# Eight paired lanes: exact mixed erasure/lie cost for trusted parity checks

[Euler's full-cube census](https://github.com/eliottcassidy2000/math/blob/615d7f752eda3ea059aa22ab4b096ccdff7f6555/research/euler-gilbreath-paired-lanes-seven-cubes.md#full-completion-below-two-billion) realizes every eight-bit logical word in each of 128 marked prime fibers once opposite slots are replaced by his consecutive-pair partition with supplied exact zero pair parities. The following result concerns any full cube of n≤8 paired logical bits.

Read both copies of all n bits once. Suppose at most t raw reports are wrong and at most e are flagged erasures. Trusted adaptive XOR queries of the true bits then distinguish zero from nonzero with exact worst-case budget

    min(n, t + floor(e/2)).

The erasures and errors count separately. No XOR is assumed to be free to obtain from the original prime sequence; this is a query model. The known within-pair parity need not be queried again.

## Lower bound

Completely erase u=min(n,floor(e/2)) pairs. On v=min(t,n-u) other pairs, report two different bits. Report zeros on all remaining pairs. Every assignment to the u+v special logical bits agrees with the same raw transcript using only v lies. On the all-zero trusted transcript a nonzero vector in the kernel of the trusted XOR checks would be indistinguishable from zero. A linear map on a Boolean cube of dimension u+v therefore needs u+v checks. Adaptivity cannot change this: use the checks the strategy chooses on the zero transcript.

## Upper bound

Let u be the number of completely erased pairs, s the singly erased pairs. Check each completely erased logical bit directly. Also group the singly erased pairs in twos and check each such group's XOR. A nonzero answer already rejects zero; on the zero branch the two surviving raw copies in each group are now reports of one common bit. Thus for u+floor(s/2)≤floor(e/2) checks, the remaining problem has duplicate reporting except for at most one marked singleton.

Each discordant duplicate uses one lie regardless of its true value. Verify its bit with one trusted check. Each remaining reported nonzero value can be verified with one trusted check; on the zero branch it costs two lies for a unanimous duplicate, and one for a singleton. Reject immediately if the raw reports already require too many lies under the zero hypothesis. The total number of checks used here is no greater than the lies debited on the zero branch.

The remaining completely-zero raw reports leave at most T lies. A nonzero rival has weight cost two per duplicate, and one if it includes the optional singleton. For even T, it suffices to choose a binary code of distance floor(T/2)+1 on the remaining logical bits as the trusted kernel. For odd T, first check the singleton if present, then apply the same code to the duplicates. The small-distance code budgets suffice:
* T=0 needs nothing; T=1 needs at most the singleton test.
* For T=2,3 one overall parity gives distance two.
* For T=4,5,6,7 use the [8,4,4] extended Hamming code or its shortening, with at most four parity checks. One elementary description takes the kernel of the eight columns (1,z) with z ranging over the three-bit words: no nonempty collection of at most three columns sums to zero. The optional singleton test only occurs at odd T.
* T≥8 can read all remaining logical bits directly.

Hence these checks cost at most T; combining with the debited budget gives at most t+floor(e/2) checks. Reading the n logical bits directly gives the independent cap n. This proof does not assume any restriction on errors across pairs beyond the single common budget.

A flagged erasure of just one physical lane never adds to the worst-case cost. Two can add one, but only before all n logical coordinates already need checks. The lower bound explains why looking only at raw bit counts would miss the erased pair.
