# Extremal omission-order banks are a marked tournament family

Let A(N) count the optimal full-read parity banks on N+1 points. By the [full factorization](https://github.com/eliottcassidy2000/math/blob/6635a41bda5131a4bd589cdaca04d187f9fb9acf/research/cauchy-gilbreath-all-minimum-positive-omission-order-banks.md), on the entire dyadic block 2^(r−1)<=N<=2^r−1, r>=3, A(N) attains its maximum exactly at the final two widths. The maximum is

    A(2^r−2) = A(2^r−1)
              = 2^(r−1) product_{j=1}^{r−2}(2^j−1).

For completeness, write the set bits >=2 of an even N in increasing order. If t_j is the sum of the earlier bits, the first choice count is 2 and every subsequent choice count is t_j. Adding a missing bit below the highest position strictly increases this product: if it becomes the first bit, the former first gets a factor at least 2; otherwise the new factor and the affected factors are at least 2. Hence the even maximum is uniquely 2^r−2. For the odd neighbor N+1, the ordinary counts are t_j+1, including 1 for the first. Since t_j>=2^j−2 for j>=2, the ratio to the even count is at most

    (1/2) product_{j=2}^{s} (2^j−1)/(2^j−2)
    = (2^s−1)/2^s < 1,

where s is the number of bits >=2. Only the final odd width gains the special Mersenne choice: its last factor becomes 2^(r−1) instead of 2^(r−1)−1. This makes the ratio exactly 1 and proves the unique pair of maximizers.

## Reversible tournament and flag dictionaries

At either maximizing width, sort the choice registers by their size and index each legal choice by its rank in that register. The register sizes are 2^(r−1) and the numbers 2^j−1 for j=1,...,r−2. The free largest register is the subset of edges incident to one marked vertex of a labelled r-tournament. Among the remaining r−1 ordered vertices, read the rank in the 2^j−1 register as a nonzero j-bit word (rank + 1). Use it for the arcs from the vertex with j successors to those successors. This is exactly the family in which every unmarked vertex can reach the final unmarked vertex along an increasing directed path using only unmarked vertices. An increasing path exists iff every non-final unmarked vertex has a later out-neighbor. The orientation of each marked edge is arbitrary. All choices decode uniquely.

The same nonzero words also build a complete flag in F_2^(r−2), taking successive nonzero directions in the successive quotient spaces, with the quotient basis fixed by ordinary row reduction. This gives another reversible address: one flag and an unrestricted (r−1)-bit word. The proportion of such tournaments among all labelled r-tournaments equals product_(j=1)^(r−2)(1−2^(−j)), also the invertibility probability for a uniform binary (r−2)-square matrix. The flag describes the parity-bank choice, not an integer Gilbreath overflow certificate.
