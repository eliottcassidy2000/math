# Exact square-owner masks for pooling short complements

This note isolates the algebraic compatibility question left between the [smooth full-octave Liouville criterion](https://github.com/eliottcassidy2000/math/blob/0ed88a4a1c6eb259a8298b856bc1dd7082f15d74/research/hardy-littlewood-pooled-octave-chowla-with-single-log-saving.md) and [short named roots](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md). It proves an interface lemma, not shifted cancellation. The [balanced unexpanded Möbius method](https://github.com/eliottcassidy2000/abstract-structures/blob/ecc9e6797ffdec14b12ac8d7f6e66fd49225ff54/concepts/exact-vs-noisy-traces/twin-deficit-balanced-mobius-full-octave.md) has no such masks because it leaves the squarefree gates inside μ.

Fix an odd q and a squarefree e with e²|q. Every root r of n(n+2) modulo q has unique ordered coprime factors q₀=gcd(q,r), q₂=gcd(q,r+2), q=q₀q₂. For a given allocation e=e₀e₂, the terms n/u and (n+2)/v meet the two expanded square conditions exactly when
```
gcd(q₀,e²)=e₀²,    u=q₀/e₀²,    v=q₂/e₂².
```
In this mask the cap u,v≤U is **one interval on the divisors q₀**,
```
q/(U e₂²) ≤ q₀ ≤ U e₀² .
```
The remaining weight λ(uv) log²(uv) times a fixed cutoff in uv is constant through all those roots: uv=q/e². Thus sum the full-octave shifted Liouville signs over the mask before taking absolute values. This fixes the allocation but does not read distinct root classes inside it. Neither an endpoint maximum nor a pass over all individual roots is required to evaluate this exact expression. Smooth individual caps can also be handled as averages of two hard caps; then use q/(V e₂²)≤q₀≤U e₀².

The number of masks at q is at most 3^m, where m counts primes p with p²|q: each may be absent from e, assigned to the first endpoint, or assigned to the second. With symmetric caps, exchanging the two owners yields identical scalar coefficients but not necessarily identical sums; they can be pooled in reflection pairs, leaving at most (3^m+1)/2 aggregated masks. This yields an observation budget, not optimality. If a theorem supplies cancellation for the maximum absolute mask total summed across q with an X/log^(2+η) allowance, then Hölder absorbs 3^m with the same fixed-moment Euler product as for 2^m: occupancy is O(X·2^ω(q)/q) below a fixed sublinear level, and marked-square factors enter that product only from p^-2. This statement controls the balanced complementary tail **once that tail has fixed complement caps**. It does not replace the separate GRH step establishing which complement ranges must be retained.

Example q=315,e=3,U=8: the two eligible divisors are q₀=5,7 when e₀=1 and q₀=45,63 when e₀=3. Indeed uv=35 forces (u,v)=(5,7) or (7,5). A universal cap q₀≤8 would hide the latter two, despite the two complements lying in the very same rectangle. This is why discarding the square-owner address is not the same as pooling over it.

The analogue in the [registered-versus-compressed window model](https://github.com/eliottcassidy2000/math/blob/a4e4879255055b8c1d305ceb7ad0de4de6b5901a/research/hardy-littlewood-twin-triangle-window-blind-trade.md) is constant coefficients within named fibers: one may add signs after identifying a common weight, but pooling first and imposing a mismatched cut can erase the needed quantity.
