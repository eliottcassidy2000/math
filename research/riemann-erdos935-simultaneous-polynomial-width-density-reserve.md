# A simultaneous density-one singleton reserve over all polynomial widths

The [one-width density-one reserve](https://github.com/eliottcassidy2000/math/blob/fdb6c3f11c2181c3fe1954a4bfb8269052b6da3f/research/euler-erdos935-cubeful-critical-width-density.md) can be made uniform in every width without the announced height inequality. Fix 0<β<1 and K=ceil(X^β). For all but O_β(X/K) starts n in [X,2X), **simultaneously for every K≤k≤X** the singleton log reserve satisfies
```
Σ_(p>k, v_p(W)=1) log p ≥ k log(X/k) − O_β(k),
W=(n+1)…(n+k).
```
This does not claim that there are no repeated large primes simultaneously. Instead it bounds their contribution to log W.

Use dyadic intervals of widths [L,2L), beginning at L=K. For any width in such an interval, the log mass of primes p>k with valuation at least two in W is at most
```
T_L(n) = log(3X) · Σ_(p>L, p²≤3X) #{1≤i≤min(2L,X): p² | n+i}.
```
A prime p>k hits at most one site of its width-k block, and if it repeats there its entire contribution is at most log(3X). The upper inventory T_L can count extra sites and primes. For each i, uniform n gives probability at most 1/p²+1/X≤4/p² for p²≤3X. Chebyshev and a dyadic sum give Σ_(p>L)p⁻²≪1/(L log L). Hence E T_L≪log X/log L=O_β(1). Markov bounds the proportion with T_L>L by O_β(1/L). Summing the geometric progression gives O_β(1/K) failure probability over all widths.

For every remaining start, the repeated large-prime mass is O(k), while the deterministic small-prime estimate in the one-width proof bounds the full contribution of p≤k by k log k+O_β(k) uniformly, since π(k)log X=O_β(k). Subtract both from log W≥k log X. This proves the assertion without assumptions on prime tuples or the height manuscript. In particular it applies at and beyond the proposed critical width on a much smaller exceptional set than discarding every block that has a single repeated prime.
