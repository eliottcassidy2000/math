# Exact shared-reservoir staircase for many equal small shores and one large shore

Extend [Euler's two-triple C>B theorem](https://github.com/eliottcassidy2000/math/blob/a9e8a02fd93b9472dd86b4e7482335171092729e/research/euler-gilbreath-exact-excess-slack-two-triples.md) and [Cauchy's Hall compiler](https://github.com/eliottcassidy2000/math/blob/33499f653e57d5a3e359223691e3f0aa9b869b95/research/cauchy-gilbreath-unequal-two-triples-large-shore-exact-shared-neutral.md). Same degree-optimal designated disjoint latent interval observer. Take t≥2 small shores of l≥3 ordinary transitions each, and one larger shore of c>l, u=tl+c odd. Let
    A=(tl+1)(c−1)+1,
    C0=((t−1)l+2)(c−l),
    B=tl(c−2)+1, S=t C0−B.
Here A is the largest bare-cut requirement, C0 the allowance of each small shore at R=A, and S the excess slack. Assume S≥0.

**Theorem.** Put
    D=max{j≥0 : l j+(l−2)ceil(j/(t−1))≤S}.
Then the sharp minimum deficit is δ=tA−D, attained at R=A, common reservoir w=ceil(D/(t−1)), and with all isolating cuts passing. The ceiling is essential when t>2. The previous two-triple result is the t=2,l=3 case. Together with [the S≤0 reallocation theorem](https://github.com/eliottcassidy2000/math/blob/f7f278bb24215edac72352cd9500a4efe8245787/research/hadamard-gilbreath-unequal-disjoint-splits-sharp-ground-reallocation.md), this solves every size vector of this form.

## Lower bound

At R=A+h, h≥0, put Δ=tR−δ, w=#outside neutral sites, J=#ordinary purchases outside own private shore. Then total private sizes are (t+1)R−Δ−w, giving J≥l(Δ+w). The sum of ordinary crossing bills is at least max(J,2J−tlw−h): outside purchases count once, other private purchases twice, and the large shore has at most h crossing purchases. Ground adds at least B+h−2w. Thus the bill is at least
    B+h+max(lΔ+(l−2)w, 2lΔ−((t−2)l+2)w−h).
Available bill=tC0+(t+1)h.

For h=0 and Δ≥0 the best integer w is ceil(Δ/(t−1)). Indeed the two affine branches meet at Δ/(t−1); when this is noninteger, flooring pays an extra l j with j the nonzero remainder modulo t−1, while ceiling pays only l−2 above the first branch at the floor. The exact minimum is lΔ+(l−2)ceil(Δ/(t−1)). Feasibility forces Δ≤D.

For h≥1 put L=(tl−2)/(t−1), α=(l−2)/((t−1)l). The weighted average of the two branches (second weight α) eliminates w, giving LΔ−αh≤S+th. If δ<tA−D, then Δ≥D+1+th. Since D+1 fails the ceiling test, L(D+1)>S−(l−2). But the preceding inequality forces L(D+1)≤S−[t(L−1)−α]h, contradiction because t(L−1)−α>l−2. Thus no larger R improves the optimum.

## Construction

Take R=A, w=ceil(D/(t−1)), and choose r_i∈[0,w] with Σr_i=D+w, filling the first groups greedily up to w. The inequality w≤floor(C0/l) follows from B≥2 floor(C0/l)+t(l−1): at Δ=(t−1)floor(C0/l), the cost is at least S, so D cannot exceed that value. To check the displayed B bound, note 2C0/l≤2t(c−l), and B−2t(c−l)−t(l−1)=t[(l−2)c−l+1]+1>0.

Give small group i a private bank of A−r_i sites and let every row in it buy those sites and the first r_i sites of a common w-site outside reservoir. Large group buys its A private sites only. Ground buys both lifts in every reservoir site and B−2w lifts on small private banks, respecting each remaining allowance C0−lr_i. This is possible because 2w≤B, and their total allowance is tC0−l(D+w)≥B−2w by the defining inequality. Individual allowance≤2(A−r_i), so physical lifts fit. The outside reservoir lies between the first two designated intervals, not adjacent to ground. Every neutral site has at least l ordinary contacts: the first group uses the whole reservoir if w>0. Consequently each added neutral site in an isolating interval has nonnegative incremental bill even with both ground lifts. All marked disjoint cuts fail, all isolating cuts pass, and total neutral sites=(t+1)A−D, as claimed.

## Exact replay

4,398 parameter combinations (2≤t≤9, 3≤l≤15, l<c≤100, odd total u, S≥0) checked integer allocation inequalities. Nine full literal interval banks replayed every isolating interval and the named mixed cuts:

|t|l|c|D|w|δ|K|d|minimum isolate|mixed bills|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
|2|3|7|2|2|84|141|57|57|56,55,56|
|3|3|4|1|1|92|137|45|45|44,44,43,44|
|3|3|6|10|5|143|210|67|67|66,66,66,66|
|3|3|10|27|14|246|357|111|111|110,110,110,110|
|4|3|5|15|5|197|268|71|71|70,70,70,69,70|
|4|3|7|34|12|282|381|99|99|98,98,98,97,98|
|5|3|4|12|3|233|302|69|69|68,68,68,68,68,68|
|2|4|9|0|0|146|237|91|91|90,87,90|
|3|4|9|12|6|303|430|127|127|126,126,121,126|

In particular (3,3,3,10) uses the unequal shrink vector (14,14,13), common reservoir14, D27, and first deficit246 at357 marks, rather than restricting to an equal shrink on all three small blocks.

## Archive routes

- [October shielded finite reservoirs](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/guarded_component_completion_20261024/sections/SHIELDED_RESERVOIR.md) insists on checking physical boundary compatibility, not merely the nominal supply. Here placing the reservoir between designated intervals prevents new isolating failures.
- [Two-clock Euclidean compression](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/weil-gilbreath-two-clock-euclidean-compression.md) keeps the remainder in a merged clock word; our remainder modulo t−1 decides the exact integer reservoir width.
- [Weighted zero-block insertion fee](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/gauss_gilbreath_zero_block_swap_budget_elimination_20261213.md) distinguishes scalar cost from vector-budget feasibility; here the construction verifies the individual remaining shore allowances in addition to the aggregate lower bound.

No result about overlapping cuts or actual prime-gap realizability is asserted.
