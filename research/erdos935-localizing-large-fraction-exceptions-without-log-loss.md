# Short-interval bound for large-fraction exceptions to Erdős #935(iii)

Fix k≥2 and η>0. Let E(X,H) count starts X≤n<X+H, 1≤H≤X, with
the 2-full part of ∏_{i<k}(n+i) at least η times the entire product.
Then, without abc,
$$
E(X,H)\ll_{k,\eta}\min\{H+1,\ X^{2/7}+H^{4/5}X^{-2/5}\}.
$$
In particular the count through X is O_{k,η}(X^{2/5}), without the logarithmic loss. At H≤X^{6/7} the nontrivial part of the local bound is O(X^{2/7}).

This extends the [Weil geometric-spacing argument](https://github.com/eliottcassidy2000/each-problem/blob/58d339d0a51e7896a5e3b5f052f7dc7159f14107/erdos-935/powerful-block-sharp-comparison-and-thin-exceptions.md) and the [Riemann dyadic Pell counting method](https://github.com/eliottcassidy2000/math/blob/7e8c43744d0ae03173d173dd60b509676cbc5ba9/research/riemann-erdos935-large-fraction-two-fifths-exceptional-set.md). The new move is to count large cores by fixing the *square parameter*, not the cubic core.

## Proof

As in the cited work, each marked slot has a decomposition n+i=s b³x² with b squarefree and s bounded in terms of k,η. Indeed valuation-one primes ≥k can occur in only one slot, and their total product divides the exponent-one cofactor of the whole block, which is ≤η⁻¹. The valuation-one primes below k contribute at most their fixed product to s at each site. No restrictions on b are needed in the upper counts below.

**Two small cores.** Suppose b≤B at the first two sites. Fix both bounded s's and cores, yielding n=A x², n+1=D y². Write u=√D y+√A x=√(n+1)+√n. For two different solutions u₂>u₁ the sum u₂/u₁+u₁/u₂ equals 2(D y₁y₂−A x₁x₂), an even integer >2. Thus the ratio is at least 2+√3, whereas the full dyadic interval [X,2X] has u-ratio <√2. Each fixed coefficient pair contributes at most one start. There are O(B²) pairs. This treatment does not require a squarefree field discriminant or an ideal count.

**A large core.** Fix which of the two sites has b>B, and fix s and x rather than b. Since s b³x²≤2X+k, we have x≪√X B^{-3/2}. The relevant values of b are in an interval of length
$$
((X+H+i)/(s x^2))^{1/3}-((X+i)/(s x^2))^{1/3}
\ll H X^{-2/3}x^{-2/3},
$$
so counting integers in that interval and summing over x gives
$$
O_{k,\eta}\!\left(H X^{-1/2}B^{-1/2}+X^{1/2}B^{-3/2}\right).
$$
If the x-range is empty it contributes zero; otherwise use Σ_{x≤U}x^{-2/3}≪U^{1/3}.

Combining gives E≪B²+H X^{-1/2} B^{-1/2}+X^{1/2}B^{-3/2}. Choose B=max(X^{1/7},(H/√X)^{2/5}), for which both error terms are at most B². The trivial interval bound finishes the proof. Dyadic summation at H=X removes the global logarithmic loss because the geometric-spacing step was applied separately in each comparable-height window.

## Transfer ledger and limits

The [shared-height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md) suggested pricing both observations on the same interval. The historical [mixed-scale certificate](https://github.com/eliottcassidy2000/math/blob/90b87e55c59828a3cc8735fe110d2cca205377f2/01-canon/theorems/THM-694-multiscale-witness-composition.md) suggests retaining both cutoffs instead of optimizing one term in isolation. The [two-sheet table midpoint](https://github.com/eliottcassidy2000/math/commit/fbd8460a66d46f0b323be49efac77777bcd4455b) suggested exchanging which coordinate is held fixed; here it exchanges counting large cores and counting short square parameters. The [October rooted-clock obstruction](https://github.com/eliottcassidy2000/math/commit/44422c827ac6a74b9f6d6fdcbeebfb11213e0894) suggests checking the overlap at comparable heights before promoting a global bound; the exact multiplicative spacing is strong enough to forbid any second point in one dyadic interval for a fixed pair.

This bounds spatial concentration of bad starts at a fixed-fraction threshold. It does not show that all sufficiently large starts are good and does not prove the n^(2+o(1)) upper bound in either formulation.
