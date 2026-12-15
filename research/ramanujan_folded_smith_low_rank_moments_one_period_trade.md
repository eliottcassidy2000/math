# Below box rank, one CRT period converts folds into a smaller moment trade

Take pairwise coprime axes a_i>1, period P=∏a_i, and one folded exponent packet modulo P/a_i for each axis. Suppose the ambient rank n is less than the [box rank](https://github.com/eliottcassidy2000/math/blob/a61a4a8afaeabb07b3a85ec4a95e1f0f23471be9/research/ramanujan_folded_smith_packets_crt_cube_rank_width.md) r=2^(d−1). If moments of degrees 0,…,h−1 are fixed, h≥2, and the width cap W is below 2P, the following are equivalent:

* two distinct spectra of rank n in width W match all folded packets and those h moments;
* there is a nonzero integer signed polynomial Q of width at most W−P with coefficient sum zero, with a root of order at least h−1 at 1, and whose positive mass is at most floor(n/2).

Thus in the first two periods the low-rank fold problem is precisely a smaller equal-moment trade, not a new CRT box search. The two original spectra are the signed sides of (x^P−1)Q, padded with common exponents if necessary.

## Why both the rank and the moment count change

Take the signed difference polynomial D of the original spectra after common translation. Project it mod x^P−1 to the full CRT array. The zero line sums remain, and cancellation when projecting cannot raise the positive mass. A nonzero zero-line-sum CRT array has positive mass ≥r. Since n<r, this projection is identically zero, so x^P−1 divides D. Conversely that divisibility automatically passes all folds.

Write D=(x^P−1)Q. The width of D is P plus the width of Q, since the extreme coefficients cannot cancel. If the width of D is <2P, the two translated copies of Q do not overlap; hence the positive mass of D equals the total absolute mass of Q, **twice** the positive mass when Q(1)=0. Over characteristic zero, moment equalities 0 through h−1 are equivalent to divisibility by (x−1)^h, by the triangular change from powers to falling factorials. The period factor contributes exactly one zero at 1. Those statements prove both directions.

## First widths with extra moments

For ranks below r, and with the indicated widths <2P:

| Known moments | Rank range | First collision width |
|---|---|---:|
| mass and determinant (0,1) | n≥2 | P+1 |
| through variance (0,1,2) | n≥4 | P+2 |
| through the third moment (0,1,2,3) | n=6 or 7 | P+4 |
| through the third moment (0,1,2,3) | n≥8 | P+3 |

The first two quotient witnesses are x−1 and (x−1)², and have the least possible degree and mass. In the third-moment cases the unique quotient at width 3 is (x−1)³ up to sign/scale/shift, of positive mass four. At width 4 the disjoint triples (0,3,3) and (1,1,4) match sums and squares and have positive mass three. Newton identities exclude smaller quotient rank for each row (and the impossibly small original ranks therefore have no collision in the two-period window). For example on folds (30,42,70,105), P=210 and r=8; ranks 6 and 7 retaining moments 0–3 first collide at width 214, whereas ranks 4 and 5 have no collision below 420. This is the full bank without packet faults, distinct from the [determinant-only one-lie frontier](https://github.com/eliottcassidy2000/math/blob/b8601ec64356bfe0eaf13437dac0b7889a7dd6a7/research/folded-smith-fixed-determinant-fault-width.md).

The reduction applies to finite folded exponent multisets, not to a claim that an observed Project 11 quotient has a certain spectrum.
