# Pollock grazing sieve: the first omitted Artin term has a sign

Continue [Ramanujan's weight-one factorization](https://github.com/eliottcassidy2000/math/commit/c92b509ad8d1ce95c8d8476783389988e4da411b). The third-order primitive-product truncation is not only close: **it eventually overestimates the constant**, with sharp logarithmic relative error

```
log(exact / truncated at Y) ~ -2/(15 Y^15 log Y).
```

Here all three separated Artin factors are treated as exact, and only the residual good-prime product is truncated. There is no GRH assumption.

For (t=p^{-4}), the exact residual Euler factors at identity, transposition and 3-cycle are, respectively,

```
(1-3t) / ((1-t)^3 (1-t^2)^3 (1-t^3)^8)
1 / ((1-t^4)^2 (1-t^6)^4)
1 / ((1-t^6) (1-t^9)^3).
```

These are obtained from the three character decompositions in the source, writing the determinant on the standard representation as ((1-u)^2), (1-u^2), or (1+u+u^2), respectively. The resulting logarithms begin with ((-18,2,0)t^4). In particular nonidentity factors are greater than one and identity factors less than one: for the last claim, the positive-degree terms of the omitted graded free Lie pieces at identity furnish factors ((1-t^j)^dim(Lie_j(V))) below one. This avoids assuming a uniform local sign.

More generally, write (W_m=Lie_m(V)) for the degree-(m) free Lie power of the three-dimensional permutation representation, and (b_m=dim(W_m^{S_3})). At every fixed extraction depth (k ≥ 2), the corresponding sharp error is

```
log(exact / truncated at Y) ~ -b_(k+1) / [(4k+3) Y^(4k+3) log Y].
```

Indeed the first omitted logarithmic term is (-χ_{W_{k+1}}(g_p)p^{-4(k+1)}), with a uniform (O_k(p^{-4(k+2)})) remainder from the formal PBW identity and analyticity at zero. The [prime-counting Chebotarev theorem](https://arxiv.org/abs/1803.02823), followed by partial summation, averages that character to its invariant dimension; for any class of density δ, its prime tail of (p^{-s}) is asymptotic to (δ Y^{1-s}/[(s-1)log Y]). The omitted remainder is smaller even if summed over integers. To ensure a nonzero leading term, choose a fixed generator (x) of the trivial line in (V) and a nonzero invariant (w ∈ W_3) from the source decomposition. The centralizer of (x) in the free associative algebra on a basis beginning with (x) consists only of polynomials in (x): comparing coefficients in (xP=Px), strip initial (x)'s from any monomial containing another letter until a forced zero coefficient. Every homogeneous Lie word of degree greater than one becomes zero when all other letters are set to zero. Consequently iterates of (ad(x)) on (w) are nonzero invariants in every degree at least three.

The character formula (m χ_{W_m}(g) = sum_{d|m} μ(d) Tr(g^d|V)^{m/d}) gives (W_4=2·1 + 4ε + 6ρ), and invariant dimensions (b_3,b_4,b_5,b_6=1,2,8,17). The result concerns the **primitive Euler product of this one chart**, not errors in counting Pollock targets.
