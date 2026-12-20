# Exactly where the binary Rule 90 price stops on a Ferrers box

[Euler's visible-dependency formula](https://github.com/eliottcassidy2000/math/blob/2fe814b878a68e07f3068950daf508fd462d6e76/research/euler-bsd-ferrers-visible-dual-first-four-thresholds.md) gives a universal lower cost 2^r F(j), where F(j)=sum_(0≤i<j) 2^(-popcount(i)), on an r-axis box with a active interior axes. It attains the bound through 2^a. The exact last equality is **3·2^(a−1)** whenever one active side has room for a second positive step. If a further point is feasible, the first price above that cutoff is exactly **2^(r−2) above the binary price**. Thus the first overflow is not merely a failure of the naive unit-bit chart; its added cost has a sharp value independent of ambient dimension except for the dilation factor.

## Setup and first extension

Work with the shifted interior downset S. The normalized cost is sum_(s∈S) 2^(-|supp(s)|), and the actual read count is 2^r times this. An active axis allows values 0 and 1; an extended axis also allows 2. Assume a≥1. Without an extended axis the capacity is 2^a and there is no overflow.

If an extended axis i exists, take the full Boolean unit cube, then add a layer x_i=2 while its other a−1 coordinates run through a binary initial segment of size s≤2^(a−1). This is a downset of size 2^a+s and normalized cost (3/2)^a+F(s)/2=F(2^a+s). Thus equality continues all the way through J=3·2^(a−1).

## Why equality cannot continue

Encode every chain coordinate in its own binary block. The resulting Boolean downset has equally many points and weakly smaller cost, rank replacing support. If S contains any coordinate value ≥3, it also contains the axis point 3e_i. That point alone makes the normalized binary-encoding comparison strict by 1/4, since support is one but popcount is two. Thus equality requires that every chain coordinate used is 0,1,2.

For J<j<2^(a+1), a binary initial segment of size j has exactly a+1 rank-one points. Equality in the decreasing-weight bound forces equality in every rank tail, hence the same rank-one count. If S uses l chains and e of them reach value 2, the count is l+e; its capacity is 2^l(3/2)^e. Under l≤a, e≤l and l+e≤a+1, this is at most 2^a(3/2)=J (in general for fixed l+e, increasing l increases the bound). Contradiction. Finally for j≥2^(a+1) the optimal Boolean rank distribution already includes a rank-(a+1) point, impossible in an equality encoding where rank equals support. This proves the exact frontier.

## Exact first gap

At j=J+1, if a coordinate reaches at least 3, encoding incurs the 1/4 loss at 3e_i. Otherwise capacity forces at least a+2 rank-one points. The binary initial segment has only a+1, so its upper tail at rank two is larger by at least one. The weight drops from 1/2 to 1/4 at this tail; all other tail gaps have a nonnegative effect. Thus the normalized cost is at least F(J+1)+1/4 in either case. For a=1, the second case simply never arises (j=4 then requires value 3).

For attainment start with the full J-point two-layer construction. Feasibility beyond J means either another extended axis is available, or some axis allows value 3. Choose the first layer along an axis allowing value 3 if it is the lone extended one. In the first case append the axis point 2e_j in the other extended direction; in the second append 3e_i. The new point has support one, all its predecessors are present, and its normalized cost is 1/2. But the integer J has popcount two, so the next binary price increment is only 1/4. The exact first post-overflow price is therefore 2^r(F(J+1)+1/4). For three active axes in a 3-by-3-by-3 interior, the visible price is 36 at j=12 and 40 at j=13, versus the binary forecast 38. For four active axes with at least two extended, it is 108 at j=24 and 116 at j=25, versus the binary forecast 112.

## What the shared structure does and does not say

* [Rule 90 and Ferrers compressed dependencies](https://github.com/eliottcassidy2000/math/blob/2fe814b878a68e07f3068950daf508fd462d6e76/research/euler-bsd-ferrers-visible-dual-first-four-thresholds.md): at the first extra half-cube the high bit can be placed without ever meeting its low bit in the same chain. The extra quarter is the exact price when a joint high-low bit or a surplus singleton becomes unavoidable.
* [Named dyadic valuation precision](https://github.com/eliottcassidy2000/math/blob/355dbe59a4b000f7eb5cb7a265c5efe1c2aa8298/research/bsd-paired-lift-padic-precision-cut-frontier.md): preserving the full bit pattern and preserving only how many chain directions are active are different ledgers; the first overflow distinguishes them.
* [Ferrers divisor staircase](https://github.com/eliottcassidy2000/math/commit/e78173e3e7bcbc625bf643de4c8f9b74a32a78): taking another step in a repeated direction does not unlock an independent new coordinate at the same price as the Boolean chart.

This is a sharp visible-dependency count after compression. It is not a theorem about spatial prime adjacency or the nonlinear Rule 30 center.
