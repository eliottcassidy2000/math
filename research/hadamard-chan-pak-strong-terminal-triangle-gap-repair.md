# A strong terminal-triangle repair of the Chan–Pak one-apex gap

Start with a transitive chain of n vertices, add a directed triangle after the chain (every chain vertex beats all three), and add an apex a. The bit b_i is 1 iff a beats vertex i. Let B be the integer given by b from most to least significant; t=1 or 2 triangle vertices beat a. Deleting a and one triangle vertex leaves a transitive tournament. After removing leading zero bits (global sources), the tournament is strongly connected whenever the chain is nonempty: a reaches the entire chain, the chain reaches the triangle, and the triangle reaches a.

Let
`Q(b)=sum_{i<j} b_i(1-b_j) 2^max(0,j-i-2)`.
Then the Hamiltonian path count is exactly
```
H = 5 + 6 Q(b) + t (3 B + (B mod 2)).
```
This uses the odd-cycle packing expansion for tournament paths (see [Stanley's X-descent slides](https://math.mit.edu/~rstan/transparencies/uf_xdes.pdf#page=73)). The triangle and apex alone have five paths. Cycles using a and chain vertices only contribute 6Q: their original nontrivial-cycle weight 2 is multiplied by 3, from the disjoint triangle being optional. Every remaining cycle uses a, a nonempty increasing chain subsequence starting at i with b_i=1, and a terminal triangle path on j=1,2,3 vertices that ends at one of the t vertices pointing to a. For each j there are t such triangle paths. The cycle is odd when the selected chain length and j have the same parity. If i<n, parity is balanced among the chain continuations: this gives 3t times 2^(n-i) after accounting for the cycle weight. At i=n the chain length is one, and only j=1,3 are eligible, giving 4t. This proves the formula, also checked by independent subset path DP for all 252 choices with n=1,...,6 and t=1,2.

## Gap census

Use the [complete one-apex census](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md) to mark the exact realizable set in the open interval between 2N²+3N+1 and 2N²+9N/2+1, N=2^r. The new bank needs only n=2r−2,2r−1,2r: after removing leading zeroes, H≥5+3·2^(n−1); also Q<2^(n−1) and 3B+(B mod 2)<3·2^n, so H<5+9·2^n. Thus higher and lower n cannot enter for r≥5. These bounds apply to the terminal-triangle bank, not all two-apex tournaments.

| r | neither bank | one-apex only | strong triangle bank only | both |
|--:|--:|--:|--:|--:|
|5|4|3|8|8|
|6|13|17|8|9|
|7|26|31|21|17|
|8|58|56|40|37|
|9|106|112|100|65|
|10|253|222|143|149|

At N=1024, this repairs 143 of 396 one-apex misses. For example b=111001000000000000, t=2 gives 2,101,151; direct subset DP verifies the count, and the complete one-apex census excludes it. At N=32 the first example in scan order is b=100001010, t=2, giving 2153. In contrast with the [ordered-product repair](https://github.com/eliottcassidy2000/math/blob/70e644a2c4fe7dcaa0c0706007c44c3575c05085/research/euler-chan-pak-two-apex-product-gap-hits.md), this realizes counts with one strongly connected block. The 253 remaining misses at N=1024 are unresolved by these two banks only.

Replay: in the one-apex reference code use r=5,...,10 and reset seen to its existing one-apex flag. Then for each n=2*r-2 through 2*r and each integer B in [2^(n-1),2^n), compute Q by summing ceil(prefix/2) immediately before each zero bit. This works because a preceding one at distance d contributes 2^(d-2) with the half-unit corrected at d=1. For t=1,2, mark the seen slot for (H-1)/2-N*N when in the open interval, OR-ing 2. The four flag counts produce the table.
