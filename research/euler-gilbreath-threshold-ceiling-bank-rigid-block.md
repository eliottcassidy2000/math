# Every ceiling-attaining Gilbreath threshold bank contains a rigid 1,112-cut block

The [full five-row ceiling theorem](https://github.com/eliottcassidy2000/math/blob/560fd20b2cbc148504224d8aed13b68c3a2d0ff2/research/gilbreath-five-row-threshold-absolute-ceiling.md) gives maximum distance 1112 and a bank of size 1154 at its earliest deadline, cut 1156. The same size is **globally minimal even with every later address allowed**. Every ceiling-attaining bank must include all of

    B = {3,4,…,1114},

and its 42 necessary additional addresses can be taken to be 1115,…,1156. No extra read at cuts 1 or 2 is useful in a minimum bank. The argument gives a full characterization of minimum banks in terms of the remaining joint disagreements, though it does not enumerate the feasible 42-subsets.

Proof: use the single complete bad tape which fails exactly the cuts of B and passes every other threshold. A bank achieving distance 1112 must include all 1112 cuts in B or that tape would have smaller distance. Next use a *different* complete bad tape passing cut 44. It passes all cuts 1 through 44 by saturation of the early prefix, and it fails every cut 45 through 1114: the deadline bound at 1114 is exactly 1070, and there are only 1070 possible failures after 44 within that prefix. Thus it disagrees at only 1070 of the compulsory B addresses. Regardless of which late addresses are chosen, at least 42 *additional* observations are needed to separate this second tape by 1112. The published bank attains both bounds at once. Cuts 1 and 2 cannot help for this second tape and therefore cannot appear among the 42 additions at minimum size.

More explicitly, a 1154-read optimum is exactly B together with 42 cuts S⊂[1115,8192] which satisfy two checks:

1. Every bad tape that matches the true prefix through cut 44 must fail every selected cut in S. This follows because such a tape disagrees exactly 1070 times on B.
2. For every other bad tape x, its number of failures on S is at least the number of agreements it has on B.

The second condition is simply the exact distance inequality after reserving B; the first isolates the subset of tapes that must contribute at every spare address. This putative replacement bank cannot use arbitrary late cuts merely because they all agree on the ceiling witness. The two witnesses certify a physical-read lower bound independent of the deadline; they do not establish uniqueness of the published late block.

This is for the measured finite five-row threshold model. It does not derive the supplied colors or prove Gilbreath's conjecture.