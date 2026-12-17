# Pool balanced Chowla roots on the full octave, with a fixed lift mask

This combines the [two-short-factor restriction](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md) with the [all-root full-octave proof](hardy-littlewood-pooled-octave-chowla-with-single-log-saving.md). This is a sufficient conditional criterion, not an estimate for Liouville.

Assume Dirichlet GRH. Fix θ>37/38, θ<1, κ>0 and a fixed 0<δ<κ, choosing the thin-shore cutoff with slack. Put B=X^(1/2+δ). Let ψ be a smooth nonincreasing cutoff, one up to 1 and zero from 2 on. For each odd q≤X^θ and squarefree e with e²|q, form one signed **full-octave** read
```
C(q,e) = Σ_(X<n≤2X, n odd, q|n(n+2))
   λ(n)λ(n+2) ψ(q₀/(e₀² B)) ψ(q₂/(e₂² B)),
q₀=gcd(q,n), q₂=gcd(q,n+2), eᵢ=gcd(e,qᵢ).
```
In the criterion it suffices to consider e≤log^K X for a sufficiently large fixed K. If for some η>0
```
Σ_(q≤X^θ, q odd) max_e |C(q,e)| ≪ X/log^(2+η) X ,
```
then Hardy–Littlewood holds. There are no endpoint maxima and no absolute value over individual roots. For fixed q,e the mask is constant on each root; the sum has cancellation across its admitted roots, which are all short-factor roots. The price is a choice of lift mask, not a demand for cancellation on excluded roots.

## Why the cut can be placed on the complement

Write n=au, n+2=bv, l=uv. In the determinant sum keep the long-divisor multiplier ψ(l/L), L=X^(2−r), for 2−θ<r<39/38 exactly as in the all-root proof. Impose the extra factor ψ(u/B)ψ(v/B). The discarded terms have min(a,b)≤3X/B and can be treated by the [GRH thin-shore discrepancy](hardy-littlewood-deficit-modular-inverse-discrepancy.md), since that result works for every fixed exponent below 1/2. Here is the cutoff justification: telescope 1−ψ(u/B)ψ(v/B) into two terms, each supported on one such short shore. On dyadic a,b boxes use the theorem with hard box boundaries, product cutoff and observation endpoints. Insert the smooth factors by summation by parts in a,b,n. All scaled derivatives through one in each variable are O(log² X), including the logarithmic determinant weight; on each transition the argument of the relevant ψ is bounded. Thus the dyadic partitions cost only log powers against the available power saving. For the continuous part, run the same short-shore argument before inserting the extra factors, or use the largest-variable signed Möbius cancellation: on the long-product region ab≫X^r, at least one divisor is ≫X^(r/2); for this variable the prescribed smooth weights have O(log² X) variation per dyadic interval and are independent of its residue after substitution of the CRT density. Removing the extra factors costs o(X). The earlier short-product calculation still supplies the full main term.

After expanding the squarefree gate and discarding the usual tail e>log^K X, q=l e². At a root, coprimality of n,n+2 for odd n forces q=q₀q₂ and assigns e=e₀e₂ uniquely. Then u=q₀/e₀² and v=q₂/e₂² **exactly**, so the new weight is indeed C(q,e)'s mask, independent of endpoint. Both q_i≤2B log^(2K)X≤X^(1/2+κ), and q≤2L log^(2K)X≤X^θ. The long remainder now is
```
Σ_q Σ_e μ(e) λ(q/e²) log²(q/e²) ψ(q/(e² L)) C(q,e).
```
At each q at most g(q)=2^{#{p:p²|q}} squarefree lifts occur. The same occupancy and Hölder estimate as for the all-root proof applies: if H_q=max_e|C(q,e)| then Σ g(q)^k H_q≪_k X log²X, using H_q≪X·2^ω(q)/q. Multiply by log²X and interpolate with the shifted hypothesis, choosing k>(4+η)/η. This gives o(X).

**What does not follow.** Squarefree q has e=1, so the root mask is a single product of two smooth caps. Squareful q need not share that same mask for all e. For example q=3²·5², e=3 removes the factor 3² from whichever side the root names, not from a preassigned side. Choosing the split from the root is valid; replacing all these lift-specific sums by one *unweighted* balanced-root sum is not justified by this argument.
