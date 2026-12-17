# Actual consecutive-prime fold runs with opposite real and p-adic orders

The [positive divisible run theorem](https://github.com/eliottcassidy2000/math/blob/68ad249eb7658dc1b6c5c7bf60b29d36f2c0b4a0/research/gilbreath-positive-divisible-runs-at-all-finite-depths.md) makes the real values and the marked valuations increase together. In fact their orders are independent. Fix finite D,L, modulus Q, and finitely many auxiliary primes. For each auxiliary prime choose independently whether its valuation should rise or fall along the row, a minimum valuation step, and a desired normalized unit to finite precision. There are infinitely many actual consecutive-prime blocks of the same gap pattern with L positive strictly increasing multiples of Q in every half-gap row through depth D, with all the prescribed valuation orders simultaneously. One can also prescribe any fixed lower bound >1 for the ratio of consecutive real values.

## Construction and exact unit rule

Take k large enough for [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/abs/1311.7003) with m=D+L+1. We construct even offsets h_j=2b_j, 1≤j≤k. For each marked prime ℓ pick a precision a_ℓ≥1, a unit U_ℓ mod ℓ^(a_ℓ), and w_ℓ≥a_ℓ also at least the requested step. Set
```
e_(ℓ,j)=E_ℓ + w_ℓ j                 for rising ℓ-adic order,
e_(ℓ,j)=E_ℓ + w_ℓ(k+1−j)           for falling ℓ-adic order,
b_j ≡ ℓ^(e_(ℓ,j)) U_ℓ mod ℓ^(e_(ℓ,j)+a_ℓ).
```
Choose E_ℓ to clear any lower bounds and the ℓ-part of Q. For all other primes dividing Q or the primorial through k, require b_j divisible by the corresponding part of Q or by the prime. CRT is applicable independently to each b_j; take representatives positive and so large that b_(j+1)>B b_j, where B is a common freely chosen constant. The h_j are admissible, because they are all zero modulo primes through k and have fewer than p distinct positions for p>k. Applying the theorem with slope 1 yields a fixed subsequence j_0<…<j_(m−1) and infinitely many x for which x+h_(j_i) are m consecutive primes.

Their half-gap array is the ordinary forward difference of the selected b_{j_i} followed by repeated absolute differences. For orders 1≤r≤D+2, signed forward differences have last coefficient +1 and the earlier terms cost at most δ=(1+1/B)^(D+2)−1 times the rightmost offset. Take B with δ<1/2. Thus each fold is positive and equals its signed formula; Q divides every such quantity. In a row the ratio of consecutive values is at least B(1−δ)/(1+δ), so it exceeds any fixed requested ratio once B is large.

For a depth-d cell put r=d+1. The valuation and normalized unit are exactly
```
rising ℓ:   valuation e_(ℓ,j_i),       unit (−1)^r U_ℓ mod ℓ^a,
falling ℓ:  valuation e_(ℓ,j_(i+r)),   unit U_ℓ mod ℓ^a.
```
These are the unique low-valuation terms in their respective signed stencils; all other terms are divisible by at least a further ℓ^a. If desired, replace U_ℓ by an independently chosen unit U_(ℓ,j) at each tile, in which case the selected units inherit the same endpoint rule. Thus a single physical cell has a real dominant endpoint and can carry different p-adic dominant endpoints in different characteristics. The prime theorem selects the fixed subsequence; it does not guarantee that a preassigned subsequence or sequence of units is realized.

**Why the marking matters.** The common modulus and positivity forget which endpoint gives the leading term. Neither fixes a valuation slope: the same real order can have falling valuations at every marked prime, or opposite slopes at 3 and 5. This is an obstruction to a location-independent interior divisibility-run bound, not any assertion about lengths as a function of the starting prime or about the anchored Gilbreath leading column.

The [rootless wheel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md) separates allowed residues from actual primes; here actual consecutive occurrence is supplied by the tuple theorem and the marks survive every subset. The [March rapidity lattice](https://github.com/eliottcassidy2000/math/commit/ae5c5eb18e46b691b80645de5e907fbf10724301) suggests keeping independent valuation axes, [July CRT stratification](https://github.com/eliottcassidy2000/math/commit/f18a751d054d177d5084dd64f88c77fc11f89e76) motivates retaining the congruence slice, and [September Syracuse Fourier profiles](https://github.com/eliottcassidy2000/math/commit/14185dda9424c238c882207abf519ccc764c3025) provide a separate warning that a projection need not preserve a local mark.
