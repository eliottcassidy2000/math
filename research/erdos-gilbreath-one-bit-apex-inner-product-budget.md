# A one-bit Gilbreath apex can require nearly n bits of exchange

Consider the absolute-difference triangle on a positive **synthetic** half-gap tape. There exist tapes with n private bits on each of two interleaved shores, public parity and public width-two bands at every site, and even fixed public shore totals and endpoints, whose apex is either 0 or 2. Computing that single output bit needs exactly n communicated bits deterministically, and between n−3 and n−2 bits with public coins and worst-case error at most 1/3 (upper bound for n≥4). Bob is the output party. This is classical communication, not linear wire restriction and not a claim for consecutive primes.

## Construction

For input bits u,v use block [3−2u, 2+2v, 3, 2]. Pad to a positive power-of-two count t of blocks with public (0,0) blocks, then append a final 3. The first absolute-difference row is exactly t blocks [1+2uv,1,1,1], including the last difference into the final 3. Subtracting 1 and dividing by 2 in that row yields a binary word. Every subsequent fold is twice the XOR evolution, since the absolute difference of bits is XOR. There are 4t−1 folds left, and in characteristic two all coefficients of (1+X)^(4t−1) are one. Thus the actual integer apex is twice the binary inner product of Alice's and Bob's input vectors.

To fix shore totals, substitute three pairs (u,v),(1−u,0),(0,1−v) before padding. Each added product vanishes. Alice's three variable-coordinate entries sum to seven and Bob's to eight, regardless of input. The total sum is 30n+10(t−3n)+3. Each coordinate has public parity and lies in a public interval of width at most two, and every half-gap lies between one and four. Fixing the left endpoint fixes the right endpoint as well. A fixed wheel can be included by scaling the entire tape by its modulus and starting at a unit residue; that only certifies wheel avoidance, not primality or the absence of intervening primes.

## Resource bounds

Let N=2^n and H[x,y]=(−1)^(x·y), so HHᵀ=NI. An exact deterministic protocol with Bob outputting gives a sum of at most 2^c rank-one signed rectangle matrices: on any transcript T=A×B, Bob's answer can depend on y∈B but not on Alice's input within A. The resulting matrix is H of rank N. Sending x attains the lower bound n.

For public coins, fix a seed whose uniform-average correlation with H is at least 1/3; worst-case error ≤1/3 guarantees one. The absolute unnormalized correlation on a leaf T=A×B is bounded by √N√(|A||B|), by the operator norm of H. Rectangles partition the entire input domain, so Cauchy–Schwarz over the leaves gives
```
correlation ≤ N^(−3/2) Σ_T √(|T|) ≤ sqrt(2^c/N).
```
In particular c≥n−log₂9, hence integer c≥n−3. Keeping the leaf sizes, rather than bounding every leaf by the same maximum, is essential to this near-exact result.

For the upper bound partition F2^n into affine 3-spaces, and each into two affine-independent four-sets (for example {0,e₁,e₂,e₃} and its complement in F2³). Use a shared uniform invertible linear change of coordinates and uniform translation on x. Anneal y by the conjugate inverse transpose and let Bob compensate the translation phase. Alice sends the index of the cell containing the transformed x, in n−2 bits. Within that cell Bob uses its majority sign for the transformed y; ties are random. In a four-set of affinely independent points, the three differences from one point are independent. For uniform y, the mean absolute majority bias is 3/8, by enumerating the eight sign triples with the first sign fixed. For uniform nonzero y it is ((3/8)N−1)/(N−1), at least 1/3 for N≥16. The random translation makes the transformed x uniform and independent of transformed y, so this success guarantee holds for each original input pair with y≠0; y=0 always outputs zero. For the original tape Bob multiplies the bit obtained by two.

This is an independently hard problem embedded in the *nonlinear first fold*. If the folded word is jointly available, the rest is just parity. For a prime-specific bound, the remaining obligation is to exhibit which adjacencies prevent these constant-total private switches, or to find a legitimate prime input distribution containing them. Neither wheel constraints nor an input-free count of possible final values can supply that step.
