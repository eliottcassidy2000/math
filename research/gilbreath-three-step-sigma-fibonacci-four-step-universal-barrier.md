# Exact three-step positive-aperture law, Fibonacci prefix and the universal four-step obstruction

Extend [Euler's positive-gap tau criterion](https://github.com/eliottcassidy2000/math/blob/6d08ed6822d56602d4c0bd04c4645d3ae9404dbb/research/euler-gilbreath-exact-positive-aperture-tau.md). This identifies exactly what unrestricted adaptive aperture renewal can and cannot do. It is a finite/infinite-length deterministic statement about the actual named right-edge comparison, not a claim about prime gaps.

For a nonempty nonnegative driver word d of length m with positive d0, write C(d)=1+sum d. Define T_x(d)=(x,|x-d0|,...), and call R_k(d) the property that EVERY sequence of k positive appends, each chosen at most the current C, has its new bottom height <=1. Thus R_1 means positive-full aperture, with zero permitted to fail, and R_2 is Euler's corrected tau condition (together with R_1). Write c_i=2 if i=0, else1, and tau(b)=min over nonnegative starting z of the sum of the outputs of T_z(b), including z.

## Exact third-append criterion

Define one further scalar suffix functional:
    sigma(s) = min_(0<=u<=C(s)) [tau(T_u(s))-u].
For m>=2, R_3(d) holds iff R_2(d), the terminal driver d_(m-1)=0, and
    d_i+d_(i+1) <= c_i + sigma(d[i+2:])   for 0<=i<=m-2.
For m=1 the terminal condition is d0<=1, with no adjacent pairs.

Proof: for every positive first x in [1,C(d)], y=T_x(d) is positive-full when R_2 holds. The next robust criterion is y_i<=c_i+tau(y[i+2:]). At stage i the reachable set is [0,C(d[i:])] (except x>=1 at stage0). This uses old positive-full: at depth0 an excess of one is harmless because x>=1, and later d_i<=C(d[i+1:]). Fix the later height u=y_(i+2) and the old suffix s=d[i+2:]. The subsequent y suffix is literally T_u(s). The largest possible y_i giving that u is d_i+d_(i+1)+u, by the triangle inequalities; it is attained by taking the first x equal to the sum of the old drivers through i+1 plus u, on the rising branch. Hence the required supremum equals d_i+d_(i+1)-sigma(s), with the same marked u in the suffix cost. At the second-last y driver, its maximum is d_(m-1)+1, and it must be <=c_(m-1); at the final y driver it is already binary. This proves both directions and generates the violating first input when any inequality fails.

## Literal Zeckendorf/Ferrers structure through the first five lengths

Always sigma(s)>=0: the first two heights of a fold through T_u(s) sum to at least its first driver u. Moreover
    sigma(s)=0 iff every s_j with j>=2 is zero.
To have equality, all output heights from index2 onwards must vanish, so all intermediate y_j at j>=2 vanish, forcing s_j=0 for j>=2. Conversely if the support is confined to the first two positions, choose u=s0+s1 (missing entries interpreted as zero); y=(u,s1,0,...), and start the next fold at u-s1 to obtain sum exactly u.

For a binary suffix with a single one at position r, length l, the exact value is
    sigma(0^r 1 0^(l-r-1)) = min(floor(r/2),ceil((l-r)/2)).
Only u=0,1,2 are admitted. At u=0 the intermediate edge is a zero prefix followed by l-r ones; its min cost is ceil((l-r)/2). At u=1 it is r+1 ones followed by zeros; choose the phase ending in zero, giving cost floor((r+2)/2), and subtract1. At u=2 the r+1 consecutive drivers of height2 have a disjoint matching of total 2 ceil((r+1)/2), so after subtracting2 this cannot improve the stated minimum. The same parity monotonicity gives the exact minima for the two binary cases.

Consequently the Zeckendorf address family of all words
  d0=1 or2; d1,...,d_(m-1) binary with no adjacent ones; final bit0;
  d0+d1<=2
is robust for three arbitrary admitted positive appends (m>=2). It has F_(m+1) members, with F_1=F_2=1. It is the *entire* robust family at lengths 2,3,4,5: the terminal zero and the short suffix ensure sigma vanishes at every adjacent pair. Counts 2,3,5,8 are exact over unrestricted nonnegative integer drivers, not just a prescribed small alphabet.

At length6 the first extra suffix position can retain a pulse past the two-index invisible boundary. For i>=1 sigma still vanishes by terminal zero, so only the first adjacent sum can exceed2. Precisely three extra robust words over all nonnegative drivers occur beyond the 13 Fibonacci words:
    300010, 210010, 301010.
Their respective suffixes from index2 are 0010,0010,1010 with sigma=1: for 0010 the single-pulse formula gives1; for 1010 use u=1 then next input1 to obtain total2, and sigma cannot vanish. Both suffixes have tau>=1 so the original positive two-step thresholds hold. In the {0,1,2} alphabet only 210010 is extra, yielding 14 rather than13. Thus the natural Fibonacci recursion literally holds first and then gains a direction from an integral suffix, as in the old tournament metagraph experience. For longer lengths this is not a claim that a Fibonacci law persists.

## Universal four-append barrier, with exact binomial construction

There is *no* nonempty driver word that has R_4. In fact any old edge d, even without assuming positive-full, admits three specified successful positive gaps followed by a specified positive gap below the current cap that fails. Let length m>=1. Apply the maximal aperture operator twice, then one below the maximal cap:
    x1 = 1 + sum d,          y=T_(x1)(d)
    x2 = 1 + sum y,          w=T_(x2)(y)
    x3 = sum w,              v=T_(x3)(w)
    x4 = sum_(j<m) v_j.
The first three bottom heights are 1,1,0. This is just cumulative suffix addition twice with an offset one, followed by cumulative suffix addition without the offset. The last three drivers of v are exactly (3,1,0), independently of all of d. Entering x4 pays the first m drivers exactly, leaving 0; the terminal 3,1,0 then returns height2. The input is positive and the new cap is x4+5. This is a completely explicit adversarial four-step word, not an existence by compactness.

The closed forms separate the original driver information from the simplex costs:
    x2=m+2+sum_i(i+1)d_i
    x3=binom(m+3,2)+sum_i binom(i+2,2)d_i
    x4=binom(m+4,3)-4+sum_i binom(i+3,3)d_i.
Verified on all 19,530 nonnegative driver words of lengths1..6 with entries0..4. If the last original driver is >=1 and m>=2, a three-append version already works: first maximal, second one below maximal, and then choose the highest positive hole. Its terminal three drivers are (2+d_last,1,0); choose the third input equal to the preceding driver sum plus d_last-1, and the final height again equals2.

## Prime-side implication and next construction

This is not an objection to Gilbreath. It identifies the unbounded-dynamic-aperture relaxation as fundamentally too broad: the universal adversary's second input is at least m+2 and its third is quadratic. Actual consecutive-prime half-gaps are o(m), since p_m is asymptotic to m log m and the [Baker-Harman-Pintz prime-gap theorem](https://doi.org/10.1112/plms/83.3.532) gives gaps O(p^0.525). Thus the large rising-branch input responsible for the universal barrier is not an actual prime-scale continuation for sufficiently large m.

This explains why [Euler's polynomial bounded-gap reserve](https://github.com/eliottcassidy2000/math/blob/2aba011792ffe2740ff71b1d26d96d26af53472a/research/euler-gilbreath-pascal-multistep-binary-reserve.md) and the finite all-phase eight-step rectangles do not conflict with the obstruction: they retain the absolute prime-scale cap instead of the expanding aperture. In fact a lower binary-tail reserve B(m)>=m^(0.525+epsilon), on the same moving frontier, together with the prime gap cap G=O(m^0.525 log^0.525 m), would permit blocks of m^beta independently varying entering gaps, for any positive beta with 0.525+beta log_2 3 < 0.525+epsilon and 2 beta < 0.525+epsilon. This is an explicit sufficient recharge target, still requiring a genuine prime-side theorem. The cited polynomial reserve gives the estimate G k^log_2(3)+k^2, so no linear-density assumption is needed.

The structural dictionary is exact: the maximum and near-maximum aperture moves are Pascal cumulative operators; repeated offset-one integration creates the triangular and tetrahedral terms; the third-order suffix slack is the missing Marked Zeckendorf direction; and the forced terminal triple is a three-step obstruction with one further external move. The full adaptive aperture has a sharp universal horizon of three admitted appends, attained for example by [1,0]; the prime-scale bounded horizon is the one to renew.
