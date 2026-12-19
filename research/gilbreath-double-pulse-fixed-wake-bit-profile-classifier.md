# Fixed wake budgets by bit profiles, plus the five-depth census

This extends the [three-depth inverse-Pascal classification](https://github.com/eliottcassidy2000/math/blob/f2ac7b4f87b9c53d6d5e18aaf1cd15f7a9d51354/research/gilbreath-double-pulse-small-wakes-arbitrary-bank-size.md) and [Hardy's four-depth classification](https://github.com/eliottcassidy2000/math/blob/0f390aca5e298a61fc527193c1b0e9deed6a0e1a/research/hardy-gilbreath-double-pulse-four-depth-arbitrary-bank.md). A fixed budget can be classified without going through exponentially many tape positions.

Put a leading double pulse at zero in an N=2^K tape and use a nonempty binary bank f elsewhere. Its live wake is s+wt(Zf), where s is its first unit site and Z is the binary subset transform. The transform is an involution and preserves s. For a budget B, enumerate s,t with s≥1, t≥1 and s+t≤B. The output support consists of t distinct address masks u₁=s,u₂,…,u_t, all the others greater than s. Its inverse is the XOR of their upsets, of size

    m = Σ_(nonempty J⊆[t]) (−2)^(|J|−1) · 2^(K−popcount(OR_(j∈J) u_j)).

This follows by expanding the XOR indicator of finitely many bits over the integers and counting the upset intersection for each OR-mask.

## The compression

Fix b, the bit length of s, and the low b bits of all the other addresses. The first address has no remaining high bits. Up to permuting the remaining K−b bit positions, all high-bit information is the multiplicity of each of the 2^(t−1) possible column patterns of the other t−1 addresses. Enumerate those multiplicities as weak compositions of K−b. They determine every OR popcount in the formula. They also determine validity: an address with at least one high bit is greater than s, otherwise compare its low bits; two addresses with equal low bits are distinct exactly when a positive-multiplicity column separates their rows. Conversely any valid profile is realized by assigning the specified columns to actual high positions. Thus no bank size is missed or added.

For fixed B this is polynomial in K, with at most O_B((K+1)^(2^(B−2)−1)) profiles, times polynomial bit arithmetic; for a given t use the exact composition count binom(K−b+2^(t−1)−1,2^(t−1)−1). Taking the resulting set of sizes for budget B and subtracting the set for B−1 gives precisely the sizes whose optimum is B. In particular a fixed wake budget can serve only polynomially many bank sizes as K grows, out of the 2^K−1 available sizes. The exponent in this upper bound is not claimed sharp.

## First counts beyond four

Exact sizes with optimum **five**, by enumerating the small output supports and inverting them:

| Tape sites | Unit-bank sizes |
| ---: | --- |
| 8 | 1 |
| 16 | 2, 3, 11 |
| 32 | 4, 6, 7, 11, 19, 22, 23 |
| 64 | 8, 12, 14, 15, 19, 21, 23, 27, 35, 38, 39, 44, 46, 47 |

Replay pseudocode: for budgets 2 through 5 and starts 1 through budget−1, choose the other budget−start−1 support addresses greater than start; XOR their bit masks of supersets with that of start, and record the smallest budget for its popcount. These are optimal only in the leading-double synthetic tape model, not an actual-prime realization.
