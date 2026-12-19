# The binary power coefficient loses one digit at every positive even excess

In the [universal-filler exact-cover gadget](https://github.com/eliottcassidy2000/math/blob/410c52f16efaea74463a8bd6b758b2d226a23d06/research/cauchy-wired-smith-exact-cover-load-law.md), let P=2^h≥4, s=τ−q, and V be the minimum binary loss. For every s≥2,

    V ≤ floor((P−1)s/2) − 1.

At every even s=2k≥2 the bound is sharp, by the [two-spine finite book](https://github.com/eliottcassidy2000/math/blob/e9fe2f6a6df21611a4b71d13016a8f1f7a876594/research/erdos-moonshine-prime-power-loss-coefficient-closed-form.md), whose exact loss is (P−1)k−1. No sharpness claim is made here for odd s. This extends the one-unit finite-excess saving at P=4 to higher powers.

Choose a minimum cover and assign each element to one of its covering rows. Every selected row has at least one private element relative to this cover (otherwise delete it), so stays occupied under all reassignments within this cover. At an occupied row j with load i_j define b_j=P−1−i_j. The sum of defects is (P−1)s. If o defects are odd, the denomination-2 charge is [(s−o)/2]_+, by summing floor((b_j+1)/2). The total possible contribution of all higher denominations is (P/2−1)s, attained as a bound by dropping their subtractions. Moreover if some defect is at least 3, denomination 4 saves at least one versus that bound, because floor((b_j+1)/4)≥1 and Ps/4≥1.

It remains to dispose of the only profiles that still hit floor((P−1)s/2): all defects are at most two and o=0 if s is even, o=1 if s is odd. A defect-two row exists since the total (P−1)s exceeds one. Choose a missing element from that row. If its current owner has even defect, transfer it to the chosen row: both affected defects become odd, raising o by two. Otherwise the two missing elements might both be held by the unique defect-one row, but if either has an even-defect owner use that one. If both have the defect-one owner, transfer both. The donor's defect becomes three and the recipient's becomes zero, so denomination 4 saves a digit. All moves are legal because neither transferred element is private to the donor. For P=4 the last branch is impossible, since that donor would have had no private element. Whenever o rises by two the denomination-2 baseline is floor(s/2)≥1, so it really falls by one. This proves the inequality.

The optimization concerns a marked tensor model. It does not prove an Erdős graph conjecture or depend on the two-spine graph being triangle-free.

**Independent completion.** [Gauss's exceptional-page construction and proof](https://github.com/eliottcassidy2000/math/blob/9cc439fd594abdce543677c1d739d1c7d1022c90/research/gauss-wired-prime-power-exact-worst-cover-excess.md) gives sharpness for odd s as well and handles excess one. Thus the qualifier above refers to this note's argument, not the status after that construction.
