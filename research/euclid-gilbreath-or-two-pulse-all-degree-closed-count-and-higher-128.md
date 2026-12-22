# Two-pulse OR feasibility: closed all-degree counts and 128-slot higher-weight completion

2026-12-22. Continue the [two-pulse census through 64](https://github.com/eliottcassidy2000/math/blob/64b339f062c538cfd6f33120165006c64f5b542b/research/euclid-gilbreath-or-two-pulse-second-weight-obstruction.md). Hadamard independently closed the [quadratic all-size feasibility and 128-slot census](https://github.com/eliottcassidy2000/math/blob/d967a4d21650cf096a1c82e1e611485b26654544/research/hadamard-gilbreath-two-pulse-quadratic-or-feasibility-128-slot-census.md). Hardy independently derived the all-order pin test (Slack 1797934848.211169) and isolated the remaining higher-degree 128-slot cases. We give the closed counts at all orders and close those 48 outstanding cases with exact two-flat witnesses.

## Definitions and closed counts

Let N=2^k, 2<=s<k, B=2^(s+1), H=2^(k-s-1), m=k-2, h=k-s-1. The moment syndrome of p=delta_x+delta_y for distinct named addresses x,y is prescribed by the high-popcount pins of Zp. Admissibility is the absence of a pinned interior 010. The completed source must have no interior isolated one after the Pascal (subset-zeta) map.

Every even-even pair is feasible at weight2. Let O count feasible odd-odd pairs and M count feasible mixed pairs, unordered (but the odd and even member distinguish the two coordinates). For s=2:
```
O = 4 binom(H,2),  M = 7N^2/64,
impossible = 15N^2/64.
```
For s>=3:
```
O=2 binom(H,2),
M=3^m+sum_{r=0}^{s-3}(2^r+1)3^(m-r-1)+(3*2^(s-2)+1)*4^h.
```
The total feasible count is binom(N/2,2)+O+M. At every order the direct weight-two count is
```
T=binom(N/2,2)+(5*3^m-1)/2.
```
Therefore the number of feasible but inflated pairs (those that require more than two actual pulses) has the closed form, for s>=3,
```
E=(3*2^(s-2)+2)*4^h - (2^(s-1)+1)*3^(h+1)/2 - 2^h + 1/2.
```
For fixed s>=3 its limiting fraction of all unordered pairs is (3*2^(s-2)+2)/2^(2s+1). The limiting impossible fraction is 3/4 minus that quantity. It tends to 3/4 as the moment order increases (first take k large for fixed s). The quadratic impossible fraction is 15/32. These are **two-pulse syndromes**, not the uniform full moment-syndrome space or actual prime frequencies.

## Proof by the two missing-bit witnesses

Number bits from zero, least significant first. Write h(j)=1[x subset j] XOR 1[y subset j]. An even forced 010 can occur only when the pulses have opposite parity. At the even center j, incrementing j toggles bit0, and decrementing j clears its first one at position t>=1, setting the lower zeros. If h(j)=1 and h(j+1)=0, the contained pulse is even and the other pulse is odd with all its higher bits contained. To have h(j-1)=0 their bits t must agree. If t=1 this says their bit1 agrees. If t>1, both bit1 are zero. Conversely if bit1 agrees, the center N-2 (and both neighbors) witnesses it. Thus mixed pairs with equal bit1 always fail for every s>=2.

At an odd center j, write D for its missing-bit set and t=min D>=1. The predecessor adds a single missing bit, while the successor fills t and sets the preceding t bits to zero. All three addresses are pinned iff |D|<=s-1 and |D|+t<=s+1. For h(j)=1 and h(j-1)=0, the contained pulse x must be odd, avoid D, and the other y must meet D. For h(j+1)=0, y must either meet D except for t or have some set bit below t (x is odd so fails to be contained in the successor in any case). Hence an obstruction is witnessed already by one of two tests:
1. Some t in 1,...,s satisfies x_t=0,y_t=1, and y has a set bit below t. Take D={t}.
2. If s>=3, some t in 1,...,s-1 has x_t=0 and there is a higher u>t with x_u=0,y_u=1. Take D={t,u}.
Necessity follows by shrinking any original D to its minimum and the higher witness, if present. Sufficiency follows by taking the indicated set directly.

For two odd pulses the first test compares their low s bits (excluding the already common bit0). At s=2 this leaves four groups by residue mod8, each of size H. For s>=3 any common zero at t<=s-1 would permit a higher differing bit to activate test 2. Thus only two groups remain: the lowest s bits all one, with either value of bit s and common residue mod2^(s+1). This gives O. Distinct odd-odd pulses are never direct OR words, since a nonzero Zp supported only on odd addresses has at least one interior one: the endpoint value cancels.

For opposite parity fix x odd, y even. At s=2 the two differing-bit1 cases have total N^2/8; the sole additional failure has x=1 mod8, y=6 mod8, of size N^2/64. This gives M.

For s>=3:
* If x_1=0,y_1=1, test 2 with t=1 forbids every higher y-only bit. Thus y's higher mask is a subset of x's, giving 3^m possibilities.
* If x_1=1,y_1=0, let t0 be the first zero of x above bit1. For t0<=s-1, put r=t0-2. The r prior bits allow arbitrary choices for y. At t0, y=0 permits any prior y, while y=1 permits only its all-zero prefix (test1). Later y can only be a submask of x (test2). This counts (2^r+1)3^(m-r-1).
* If t0=s, retain the same prior count but the h higher bits of both pulses are unrestricted. If no zero occurs by s, x's bits2,...,s are all one and y has 2^(s-1) choices there. Together these two cases count (3*2^(s-2)+1)*4^h.

For direct OR rather than pinned OR, allow singleton and two-element D at all bit positions (no depth limit). The first branch still contributes 3^m. The second branch contributes sum_{r=0}^{m-1}(2^r+1)3^(m-r-1)+2^m=(3*3^m-1)/2. Together with even-even this proves T. Summing the geometric terms then subtracting T gives E.

Executed independent exact pin and direct mask replay through k=9 for all s=2,...,k-1. Example k=7: s3 E=302, s4 E=99. This also agrees with Riemann's different all-syndrome entropy calculation, but samples only the two-pulse special subset.

## Sharp weight tables at N=128

| moment order | wt2 | wt B-2 | wt B | wt 3B/2-2 | impossible |
|---:|---:|---:|---:|---:|---:|
|2 (Hadamard)|2623|1062|414|189|3840|
|3|2623|140|124|38|5203|
|4|2623|38|51|10|5406|

For s3 enumerate all 94,488 affine four-flats, and s4 all 10,668 affine five-flats. No minimum-flat correction exists in the 38 and 10 exceptional cases respectively. The [classical Reed–Muller low-weight theorem](https://doi.org/10.1109/TIT.1970.1054545) says the next correction weight is at least 3B/2. We explicitly found two minimum flats for every one of those 48 targets, intersecting in B/4 points with their symmetric difference containing both target pulses. This attains 3B/2-2 (22 and 46 respectively). Example cubic pair (23,120) was difficult: its two flat bit masks are 0x181800004242000024240000818100 and 0x81000018004224000024420018000081, giving the final completion 0x80181818000066000000660018018181. The search is not relied upon for lower bounds; [all explicit witness masks and exact verifier](https://github.com/eliottcassidy2000/math/blob/c0366b1d40f17514db5ced975a1d3c75967c5923/research/code/euclid-gilbreath-or-two-pulse-higher-128-exact-witnesses.js) checks affine closure, intersections, inclusion of pulses, exact weight, and OR adjacency.

## Archive links and remaining arithmetic

* [Pascal forcing digit automaton](https://github.com/eliottcassidy2000/math/commit/85cfbeaf45a2adc01e88a932c6493b0db8ca0c5f) similarly retains just the first live digit and exact borrow state instead of a full carrier. Here at most two missing bits determine the pin conflict.
* [Optimal cyclic Lucas banks / binary trie](https://github.com/eliottcassidy2000/math/commit/bb2b19e873d9e84fd01b8f9569b67e737e3d20cd) shows the distinction between fixed and missing bit levels; here the first absent bit determines the count of future subset choices.
* [Selfridge forced binary-ternary trie](https://github.com/eliottcassidy2000/math/commit/a68e8999e6006b3e97eb620cffd91d74a8987146) uses three residual guard choices and explicitly distinguishes a palette proof from an unrestricted one. Our 3^m factor is a literal three-choice digit process, similarly restricted to the OR model.

No prime-height premise is established by these combinatorial counts. The next precise question: classify the inflated weights among the feasible pairs for arbitrary k and s, rather than relying on exact finite affine-flat searches. Or combine the mod-3 OR certificate with the integer height and actual prime adjacency.
