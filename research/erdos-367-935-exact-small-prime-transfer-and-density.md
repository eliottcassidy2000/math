# Erdős 367 and 935: exact small-prime transfer and an unconditional density bound

**Proved here:** the exact transfer between the two block statistics and a sparse-exception result. **Not proved here:** the pointwise upper bounds. The public [367 statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/367.lean) concerns the product of per-entry powerful parts; [935](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/935.lean) concerns the powerful part of the product. The linked Foundation-0 [367](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/Erdos367FromAbc.lean) and [935](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/Erdos935FromAbc.lean) upper-bound declarations take the hypothesis `habc : FCAbc`. The linked project also gives an [upstream bridge](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/FCBridge.lean); an assembled unconditional formal claim would stand or fall with that upstream ABC theorem and the matching signature. This note does not certify the upstream proof.

## The exact and optimal conversion

Write B(m) for the product of full prime powers of m having exponent at least two. For k≥2 fixed, put W = n(n+1)⋯(n+k−1), A = ∏_i B(n+i) and D = B(W). Then
```
D/A = ∏_{p≤k−1} p^{e_p(n)},
e_p(n) = #{0≤i<k : v_p(n+i)=1} if there are at least two p-multiples; 0 otherwise.
```
Indeed if at most one entry is divisible by p, both calculations retain the same power or both discard it. If several entries are divisible by p, every occurrence survives in B(W), whereas each valuation-one occurrence is dropped in A. For p≤k−1 there are possibly blocks with exactly one multiple, when the second branch of the formula applies. This correction is essential, e.g. at k=3,p=2 and odd n with n+1 of valuation one. The exact ratio is periodic in n modulo ∏_{p<k}p².

The best possible constant in A≤D≤C_k A is `C_k=∏_{p<k} p^{M_p(k)}`, where
```
M_p(k) = (p−1) floor(k/p²) + min(p−1, ceil((k mod p²)/p)).
```
A whole p²-cycle contains p−1 valuation-one residues. In the remaining interval the valuation-one sites occur p apart except for one gap of length 2p. Hence the largest number in a remainder r is min(p−1,ceil(r/p)); start at the first site just beyond the gap. When this gives two or more sites the activation condition is automatic. The only remaining maximum of one for p<k is p=2,k=3 or 4, realized by choosing a block containing a residue 2 and a residue 0 mod 4. The simultaneous maximizing residues exist by CRT, and recur infinitely often. For k=2,3,4,5,6 the constants are 1,2,18,36,900. Direct residue enumeration checked the local formulas through k=24.

More generally, at cutoff r≥2 the excess exponent is the sum of the valuations strictly between 0 and r, included only when the sum of all valuations in the block reaches r. The threshold can be read from valuations truncated at r, so the exact ratio is periodic modulo ∏_{p<k}p^r. The transfer does not preserve exact leading constants; it preserves bounds of exponent 2+o(1) in both directions. Thus the main pointwise parts of 367 and 935(i) are equivalent regardless of abc.

## Unconditional density for 935(iii)

Let S(m)=m/B(m), the product of primes occurring exactly once. From the transfer,
```
∏_{i=0}^{k−1} S(n+i) = S(W) · D/A ≤ C_k S(W).
```
If B(W)/W ≥ 1/Y, at least one of the k entries therefore has S(n+i)≤(C_k Y)^(1/k). The number of m≤2X with S(m)≤Z is O(√(XZ)): any such m can be written s a² b³ with s=S(m)≤Z, b squarefree, and the count follows by summing √(2X/s)b^(-3/2). Hence for fixed k and Y≥1 at most O_k(X^(1/2)Y^(1/(2k))) starts n≤X satisfy B(W)/W≥1/Y (enlarge constants for X<k). The same estimate, with a fixed factor in Y, holds using B(W)/n^k for n≥1. In particular 935(iii) holds in density, and outside O_k(X^(1/2+δ/(2k))) starts in [X,2X] the ratio is <X^(-δ), for any 0<δ<k. This does not rule out an infinite sparse family of bad starts.

The archive analogy is the [wheel-blind twin-window trade](https://github.com/eliottcassidy2000/math/blob/a4e4879255055b8c1d305ceb7ad0de4de6b5901a/research/hardy-littlewood-twin-triangle-window-blind-trade.md): grouping can hide the origin of a small-prime contribution. Here the correction is finite and exact because a large prime cannot mark two positions in a fixed interval. This says nothing about a gap-two prime estimate.
