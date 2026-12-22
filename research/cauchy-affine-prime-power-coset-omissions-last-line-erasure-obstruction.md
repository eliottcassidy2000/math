# Prime-power coset omissions: cheaper clean covers that still fail at the last line

December 22. Gauss's all-prime residue obstruction (Slack 1797919422.204549 and 1797919450.102089) applies to four-direction double covers with one online erasure. [Hardy's line-count lower bound](https://github.com/eliottcassidy2000/math/blob/244434c129b38275a0a55da9366da82c23b2e9c9/research/hardy-affine-plane-one-erasure-unbounded-gap-four-direction-screen.md) is valid over every affine plane. [Euler's ternary quotient counterfamily](https://github.com/eliottcassidy2000/math/blob/bc4af668d2d793dac553be6cd2cf334c7287a95f/research/euler-affine-nonprime-four-direction-quotient-counterfamily.md) independently disproves the clean cap at q=3^f. Here we give the whole saturated two-coset family over arbitrary characteristic and a general late-erasure obstruction showing why those cheaper clean covers do not immediately improve the live budget.

## 1. General quotient family and exact saturated census

Let F=F_q, choose lambda!=0,1 and let H be a proper nonzero additive subspace invariant under multiplication by lambda. Equivalently H is a vector subspace over k=F_p(lambda); lambda-1 acts invertibly as well. Put h=|H|>=2, V=F/H, ell=ord(lambda). The four directions are x,y,y-x,y-lambda x.

Fix omitted labels A=B=H in the first two directions. In the quotient V, choose Cbar to be a nonempty proper union of the lambda-multiplication orbits on V\{0}; let Dbar be its complement in V\{0}. Pull back to C,D. These four omitted sets have no triple concurrence. Indeed intersection of x,y in H forces both other labels in H, so no third; along either of those omitted directions the remaining labels in C,D cannot coincide after translation by H or multiplication by lambda. Algebraically the four tests are
    C cap (B-A)=empty,
    D cap (B-lambda A)=empty,
    D cap (C+(1-lambda)A)=empty,
    D cap (lambda C+(1-lambda)B)=empty.
They all hold. The omitted sizes total q+h, so the complementary double cover has only 3q-h selected lines and every omitted size>=h. In particular it respects the q-2 direction caps and beats the prime-field clean obstruction as soon as h>=2.

In fact this is the full maximum-total classification at fixed A=B=H. On an omitted vertical line A, all intersection coordinates of other omitted lines are distinct, so |B|+|C|+|D|<=q and total<=q+h. Equality means C,D partition F\H. Because D misses C+H, each nonzero coset lies entirely in C or entirely in D: otherwise select c,d in that coset and get d in C+H. Then D misses lambda C, and multiplication is bijective on the nonzero quotient, so lambda C=C. This is exactly the family above.

Every nonzero quotient vector has a lambda orbit of length ell, since (lambda^j-1)v=0 only if lambda^j=1 in k. Therefore the exact count of saturated labeled pairs C,D at fixed A=B=H is

    2^((q/h-1)/ell)-2,

excluding empty C and D. There are positive examples iff q/h-1>ell. This includes q=p^f with p>=5,f>=2 and lambda=-1,h=q/p (quotient dimension one over F_p). In characteristic three lambda=-1, use quotient dimension two over F3 and f>=3, h=q/9. In characteristic two choose lambda in F4\F2, quotient dimension two over F4 and extension degree over F4 at least three, e.g. q=64,h=4. This construction depends on a proper invariant subspace; it does not claim every lambda admits such a witness.

At q=25, lambda=-1 and quotient F5, the two choices Cbar={±1},Dbar={±2} or swapped give omitted (5,5,10,10), 70 selected instead of cap 73. At q=27, quotient F9 as an additive F3 plane, choose one opposite pair for Cbar and the other six for Dbar: omitted (3,3,6,18), 78 selected, the same total as Euler's differently arranged ternary family. The q25 case has two tight directions of size h, q27 also has two.

## 2. Why these cheap clean covers cannot certify a smaller live budget

Here is a general lemma, not restricted to subspaces. Suppose four nonconcurrent omission sets have total q+h, and at least TWO different directions contain exactly h omitted lines. Every point is covered at least twice by the complementary selected lines. On any omitted line of a size-h direction, the other directions provide exactly q omitted-line intersections, all distinct by no triple concurrence. Therefore every point on that omitted line has exactly two omissions, i.e. exactly two selected incident lines.

Any selected line L is nonparallel to at least one of the two tight omitted directions. It meets all h omitted lines of that direction at distinct points, so it contains at least h points with exactly two original selected lines. Removing L makes all these points deficient. Every other physical line, including a possible repair line, meets L in at most one point. Therefore at least h EXTRA successful line names outside the selected cover are required to repair one erased selected name, regardless of which name it is.

This implies a chronological obstruction. Let C0 denote a specific such selected cover of size 3q-h. If a purported deterministic one-erasure algorithm, aiming at no more than 3q-2 successful names, has an honest path whose final bank contains C0, choose the last line L of C0 queried on this honest path. Erase it instead, leaving all 3q-h-1 other C0 lines already selected. Any earlier reads outside C0 may repair at most one of the h deficient points apiece, and all future successful lines outside C0 are subject to the same bound. The final bank must contain at least h successful names outside C0, so its total is at least 3q-1. Contradiction. This proof allows arbitrary earlier extras and arbitrary adaptive changes after the erasure. In particular it does NOT just assume the clean cover was minimal, nor that the repair algorithm sticks to the same cover.

Thus EVERY one of the saturated coset covers above is forbidden as a contained subcover on any improving clean path. Euler's independent ternary family (6h,h,h,2h) is covered by the same lemma. A genuinely different prime-power cover with no such tight pair (or some new strategy) is needed to beat the serial upper bound. This establishes an obstruction to a class of online strategies; it is not a proof that the live surcharge is q-1 over every nonprime field.

## 3. Exact finite checks

Direct vector-space replay for lambda=-1, using addition in F_p^f and H the first coordinate axis:

q=25, h=5: omitted (5,5,10,10); selected 70; counts of points with selected multiplicities 2,3,4 are (325,100,200). Each selected line has 5 to 10 (indeed vertical/horizontal exactly 10) double-covered points.
q=27, h=3: omitted (3,3,6,18); selected 78; point counts (261,288,180); selected-line double-covered ranges 3 to 9.
q=49,h=7: omitted (7,7,14,28); selected 140; point counts (1029,686,686); selected-line double-covered ranges 7 to 21.

Independent anchored bitset enumeration over F4,F8,F9 for every normalized lambda !=0,1, requiring all four omitted sets to have size >=2, found no witness with total q+2. The largest total in F8 and F9 was 8 in every direction chart; F4 has no four nonempty sets of size 2 meeting the tests. Do not extrapolate those small cases to larger prime powers.

A simple construction verifier uses vector addition modulo p. Enumerate all q² pairs x,y; mark membership of their four labels x,y,y-x,y+x in A,B,C,D; require at most two hits. On each point with exactly two selected labels, increment both selected named-line counters. This reproduces all displayed counts and the repair-deficit lower bound.

## Three archive routes

* [March S176 coset tower](https://github.com/eliottcassidy2000/math/commit/bbf953fb21378a22384bcf2c3a706c4ddb482e36) distinguishes a labeled object and its projected orbit. Here each quotient label carries h physical lines; the saturated census is explicitly for named quotient orbits and lifts, not only their total size.
* [March Petersen/Kneser Cayley fractional covering identity](https://github.com/eliottcassidy2000/math/commit/744cd2b3cb1065ce3ce29de674b9544f4bff9c17) contrasts a static ratio with a structural graph cover. Our cheaper exact clean incidence budget likewise cannot substitute for a chronological repair budget; the h distinct deficient points force the extra line cost.
* [Gilbreath folded optimal-bank fault overhead](https://github.com/eliottcassidy2000/math/commit/632061414b783f233e7b78adb09b246769de3793) distinguishes extension of one particular readout from a different physical bank. Here the no-go targets precisely any strategy containing a specified saturated subcover, not all banks.

Exact quotient construction and online obstruction. General prime-power live cost, unmarked tournament enumeration and Gilbreath remain open.
