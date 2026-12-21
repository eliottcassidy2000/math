# Two arbitrary Gilbreath appends certified by the old right-edge matching

A different sufficient inequality from [Fermat's last-overload aperture](https://github.com/eliottcassidy2000/math/blob/2bde3009d022b9a6c77089067b7e29c33a89973f/research/fermat-gilbreath-last-overload-exact-right-interval.md) and [Hadamard's sharp one-step budget151](https://github.com/eliottcassidy2000/math/blob/1cad4f45a51af77901110aa45f0fa33cbd00626f/research/hadamard-gilbreath-million-sharp-right-budget151.js). This test certifies a rectangle of two successive *hypothetical* gaps, with the same actual old prefix; the intermediate edge need not be supplied.

## Uniform two-append criterion

Let d_0,...,d_(m-1) be the old right edge, and let a hypothetical next gap x in its exact aperture produce y_0=x, y_(i+1)=|y_i-d_i|, so y_m<=1. Write M_i for the maximum weight of a matching in the path whose successive edge weights are d_i,...,d_(m-1). It has the exact recursion M_i=max(M_(i+1),d_i+M_(i+2)), M_m=M_(m+1)=0.

For any x, each edge implies d_i<=y_i+y_(i+1), and summing along a matching shows
    sum_(j>=i)y_j >= M_i.
Also y_i-y_(i+1)<=d_i. Therefore
    y_i-1-sum_(j>i)y_j <= d_i-1-M_(i+2).
So it suffices that every nonbinary old driver d_i satisfies **d_i<=1+M_(i+2)**. Drivers <=1 pass automatically; the last y_m<=1 passes because x was in its aperture. Under this condition *every* allowed x creates a new no-overload edge, and the whole second-gap interval [0,1+M_0] is safe for every such x. The argument never chooses different possible intermediate edges for the matching and the cap: both inequalities hold on the same y. In particular a large new nonbinary height can extend far beyond the old nonbinary front without causing overload there, because d_i<=1. This differs from using matching on known actual right-edge suffix magnitudes: it is uniform over all intermediate x.

If an old edge is known to have binary tail from h onwards, every high index of the new edge is located without a fixed global row: after depth h, while y>1, a driver 1 decreases y by one and 0 leaves it fixed. When y first becomes <=1 it stays binary for the remainder. Thus h' is either an earlier last-high location or the exact waiting time for y_h-1 ones in the old binary tail. This is a moving-front criterion.

## One million actual-prefix rectangles

Independent C++ exact sieve through prime 16,290,089, 1,048,576 appended half-gaps, and the first additional gap. Track the actual moving binary front by induction, starting with the empty edge. A scan of at least 147 entries proves the actual last nonbinary depth never exceeds 145 (row146 is binary throughout); its maximum occurs at prefix ending 11,116,219. At the familiar old one-step budget, the exact adaptive width stays <=151.

For the new uniform two-step test, a matching scan of 209 entries suffices on every old prefix, except a single tiny genuine exception resolved below. Beyond the first209 prefixes the smallest overload slack is 15. The bound also covers every available actual *second* next gap (1,048,575 such checks). This fixed scan width is sharp for this particular matching-cap rule: at the prefix ending 15,203,963 (rank983012), the next two half-gaps are 7 and 77, and width208 is insufficient while209 pays the latter. Width177 already pays every tested no-overload inequality, but fails some second-gap caps. This is a stronger robust rectangle property, so it costs more than the one-step budget151.

The single exception is the prefix ending prime29 (eight half-gaps), old edge [3,1,0,0,0,0,0,1]. Its aperture is [0,6], M_0=4. Literal folds for x=0,1,2,3,5,6 satisfy no-overload. For x=4 the new edge is [4,1,0,0,0,0,0,0,1], cap7, highest hole0; its successful set is [1,7]. Hence even at this exception **every positive second hypothetical gap <=5 is safe**, and the physical two-positive-gap rectangle remains true.

This is a verified finite statement over all 1,048,576 true old prefixes, not all earlier hypothetical gap histories. It retains the same driver tape and couples all possible first gap values to the same second budget.

## Next proof target and structural extension

The exact path matching is the two-color incidence tensor dual (an edge must be paid by one or both of its neighboring future heights). Opposite shore selection is the same primitive matching geometry as the tournament seam; the moving frontier is a first-hit Ferrers staircase, and powers-of-two binary suffix transport is independent of how far the large values moved. More generally, for k successive hypothetical append layers, triangle inequalities give
    d_i <= sum_(r=0..k) binom(k,r) y^(k)_(i+r).
A nonnegative packing of these marked binomial columns with each row load <=1 bounds the mass of the final edge uniformly over *all* entering gaps. The k=1 matching is integral and exact as a packing; higher k need not be integral. This offers a precise multi-step extension of the old Pascal Smith/Frobenius comparison frame.

A related elementary height renewal: if the old binary tail contains B ones and all old driver heights and new entering gap are <=G, then spending at most G-1 tail ones cools the new value to <=1. Thereafter toggle parity; the new binary tail has at least floor((B-G+1)/2) ones, irrespective of the ordering of the old ones. Thus sufficient renewal for k arbitrary appends follows from B >= (2^(k+1)-1)(G-1), though this exponential reserve is not an infinite proof. The actual prime problem is to recharge the marked matching reserve at the necessary rate, not just verify that many individual gaps have fallen. The current two-step theorem is an all-input robustness improvement at finite prefixes and isolates an exact future inequality.
