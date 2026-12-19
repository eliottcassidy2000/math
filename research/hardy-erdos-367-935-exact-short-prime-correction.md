# The exact small-prime correction between Erdős #367 and #935

Let B₂(m) keep each entire prime power p^e with e≥2. For k consecutive integers starting at n≥1 put
```
P = ∏_{i=0}^{k−1}(n+i),   A = ∏_{i=0}^{k−1} B₂(n+i),   B = B₂(P).
```
The ratio B/A is determined by n modulo the product of p² over primes p<k. Its exact maximum, attained on a full progression, is
```
C_k = ∏_{p<k} p^(ceil(k/p) − floor(ceil(k/p)/p)).
```
The first eight values are 1, 1, 2, 18, 36, 900, 900, 44100. In particular at width three the ratio is 2 for even starts and 1 for odd starts. This supplies the sharp unconditional comparison, not a proof of the common n^(2+o(1)) upper bound.

## Exact local rule and proof

For each p let a be the count of sites divisible by p and b the count divisible by p². If a≤1 then the block product and the separate product count exactly the same p-adic contribution. If a≥2 then the block product retains the *entire* total valuation and the separate product drops precisely the valuations equal to one; the exponent of the ratio is a−b. Only p<k can divide two distinct sites. In a given class mod p there are a≤M=ceil(k/p) equally spaced sites; changing the starting lift mod p² cycles the subprogression of p²-divisible sites through all offsets, and the minimum b is floor(a/p). Since a−floor(a/p) is nondecreasing, choose a class mod p with a=M and a lift attaining the minimum b. These choices are independent by CRT, giving an actual progression attaining C_k, not just an upper bound. All local distributions may be combined exactly by CRT. High prime powers and larger primes cancel from the comparison; they are not bounded by this argument.

## Which parts are closed by the linked source?

At Foundation-0 commit e5a2b33c68a5c450689dbaa25e0965e60a2e2061, the universal upper bound in [Erdos367FromAbc](https://github.com/Foundation-0/math0/blob/e5a2b33c68a5c450689dbaa25e0965e60a2e2061/studies/abc-erdos-closures/lean/Erdos367FromAbc.lean) and parts (i), (iii) in [Erdos935FromAbc](https://github.com/Foundation-0/math0/blob/e5a2b33c68a5c450689dbaa25e0965e60a2e2061/studies/abc-erdos-closures/lean/Erdos935FromAbc.lean) take an explicit FCAbc hypothesis. The same latter file contains the **unconditional** Pell-based disproof of a uniform O(n²) bound, stated for #935 at every width at least three, and for #367 via its width-three witness and monotonicity. This is a source audit of theorem signatures, not a rebuild or a certification of the separate abc artifact. The exact comparison above shows one can target either formulation without paying any factor that grows with n.

An unconditional thin-exception estimate is available. For fixed k and 0<α≤k, the number of n in [X,2X] with B>n^α is O_k(X^(1−α/(2k))), with a constant uniform in this α range. Indeed A≥B/C_k forces some B₂(n+i) to exceed C_k^(−1/k)X^(α/k). Write a powerful integer uniquely as a²b³, with b squarefree, to see that their count below T is O(sqrt T). Summing the multiples of relevant powerful divisors up to 2X+k gives O(X/sqrt Y+sqrt X) for B₂(m)≥Y: partial summation bounds the reciprocal tail, and the +1 errors contribute O(sqrt X). This does not exclude an infinite exceptional set. To reach the common worst-case conjecture one must rule out the simultaneous large powerful parts, not improve the fixed overlap constant or the density-one estimate.

Finite replay: 1,883,150 local residues for widths through 100; 180,000 direct consecutive windows for widths through 12. The proof is not finite-range dependent.
