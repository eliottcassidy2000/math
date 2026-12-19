# A linear marked-cluster recurrence for the cap-three carry

[Littlewood's cap-three parity-death formula](https://github.com/eliottcassidy2000/math/blob/5cff71836d26a66dc656e65fb93bf61388ea1f9a/research/littlewood-gilbreath-cap-three-pascal-carry-and-prime-gate.md) simplifies the [odd-ancestor interval expansion](https://github.com/eliottcassidy2000/abstract-structures/blob/3cce6e1c9d40a2bf4a1d42cb92ec591a7d5acc30/abstract-concepts/gilbreath-cap-three-all-parity-fibers-exact-degree.md). If parity first dies at depth s≥1, write m=n−s for input length n. The even apex's high bit is the XOR of the ANDs of s consecutive good bits, over starts u that are binary submasks of m. A good bit means the input at its site has the extremal value matching its fixed parity (0 or 3). This note counts the resulting carry for independent fair high bits even when the Pascal windows overlap. The count is for this model, not for actual prime high bits.

## One pass through marked starts

More generally let 0≤u_1<…<u_M≤m be any distinct marked starts, I_j=[u_j,u_j+s−1], and Q the XOR of their all-good events. For independent fair good bits,
```
E[(-1)^Q] = sum over marked subsets T of (-2)^|T| · 2^(-|union_{j in T} I_j|).
```
For a nonempty subset, extending it from its last start u_i to u_j increases the union length by precisely min(s,u_j−u_i). This statement includes a partial overlap and a disconnected new interval; no independence between the windows is used. Let F_j be the contribution of subsets with final start u_j. Then
```
F_j = -2·[ 2^(-s)(1+sum_{i<j:u_j−u_i≥s} F_i)
            + 2^(-u_j) sum_{i<j:u_j−u_i<s} 2^u_i F_i ].
E[(-1)^Q] = 1 + sum_j F_j.
```
A pair of prefix/sliding sums processes the sorted start list in O(M) arithmetic operations (with integer powers of two shifts), rather than visiting the unmarked sites or enumerating subsets of windows. For an integer-only replay put A_j=2^(s+u_j)F_j, keep L=sum_far A_i·2^(m−u_i) and B=sum_near A_i. Then
```
A_j = -2·[2^u_j + L / 2^(m−u_j+s) + B],
2^n E[(-1)^Q] = 2^n + sum_j A_j·2^(m−u_j).
```
The indicated division is exact because each far index satisfies u_i≤u_j−s. This is a bound on the number of exact arithmetic operations, not a unit-cost bound on their bit lengths.

## Full formula when the parity dies at depth two

At s=2, the marked windows are edges on a string. A run of L consecutive marked edges has signed expectation 2^(−ceil(L/2)). Sum over the good bit at the first vertex: its neighbor must be zero for a surviving contribution, at probability 1/2. This removes the first two edges and gives the recurrence E_L=E_(L−2)/2 for L≥2; E_0=1 and E_1=1/2. Different runs have disjoint vertex sets.

Write ℓ for the number of trailing ones in the binary expansion of m. Its submask starts have runs of exactly 2^ℓ consecutive starts, with 2^(popcount(m)−ℓ) such runs: within any choice of the higher bits, the low ℓ bits are free, and the next bit is forced zero. Hence the exact probability of height 2 is
```
Pr(height 2) = (1−2^(-e))/2,
e = 2^popcount(m)                  if m is even,
e = 2^(popcount(m)−1)              if m is odd.
```
This includes the overlapping runs, where treating individual windows as independent overstates the carry. For example at m=7 and s=2 there is one run of seven edges and the probability is 15/32, not (1−(1/2)^8)/2.

Independent exact replay compared the cluster recurrence with a trailing-run-count dynamic program at all 1,152 pairs 1≤s≤12, 0≤m≤95, and checked the closed formula at all 96 depth-two cases. The [cap-ten consecutive-prime witness](https://github.com/eliottcassidy2000/math/blob/17a897d4d18fda779021f34574c3a2f6df622d0d/research/littlewood-gilbreath-cap-ten-even-carry-and-31-gap-wheel.md) highlights why a probability formula on synthetic high bits cannot be directly assigned to a prime-gap row: both zeros and threes of the derived row can be good bits, and their ordering is forced by earlier integer gaps.
