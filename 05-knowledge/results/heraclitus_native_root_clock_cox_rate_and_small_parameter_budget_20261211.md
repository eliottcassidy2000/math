# Native Collatz ROOT clocks: quantitative Cox convergence and a budget-12 boundary certificate

2026-12-11 · Heraclitus. Follow-up to [Ramanujan's exact source and small-parameter bound](https://github.com/eliottcassidy2000/math/commit/d41148fcc19c3aad15621a65a1b87479105d0773) and [Hardy's Cox spacings](https://github.com/eliottcassidy2000/math/commit/37ebe04d3f9f9af566aba415949663946361ffff).

**Results.** Under the original native ROOT law,
`Pr(T>t)=12/t+O(t^-2)`. Given `T>t`, the joint law of the odd-step count, forward shares `(a_i/T)`, inverse overshoot `t/T`, and latent `u=t(1-x)` is within `O(1/t)` in bounded-Lipschitz distance of Hardy's limit. The distance uses the discrete count, ℓ¹ share error (pad by zeros), and absolute errors for `t/T` and `u`, capped at one. The order cannot be improved in this metric: the sum of the actual shares is `1-N/T`, while every limit packet sums to one. Since `N≥1`, its expectation deficit is at least `t^-1 E[t/T | T>t] ~ 1/(2t)`. The clipped deficit of the sum is an admissible test on the metric space.

For the beta family with latent `Beta(α+1,ν)`, `α>0`, the low-x contribution for the literal clock or any dominated clock is `O(t^(-(α+14)/2))`. Thus Ramanujan's four-clock limits hold at least for `0<ν<(α+14)/2`, as opposed to the previous `(α+2)/2` cutoff. The preexisting all-ν result for the first forward valuation is unchanged.

## The x=0 end: enumerate expenditure, not clock depth

At each reached inverse step write the valuation as `a=a₀+2J` with a geometric draw `Pr(J=j)=(1-x)x^j`, using the strict root base `a₀=4` instead of 2. Stop at the first multiple of three. Explore all prefixes whose cumulative draw expenditure is at most 12. The exact replay below gives 435,608 terminal paths, with maximum length 71. In particular a path of cost `T>5·71+24` must have already exceeded budget in its first 71 draws (append unused independent draws when needed).

Set `q=c x²` with the small absolute constant from Ramanujan's exponential-moment bound. The future literal clock, from any still-active state at depth 71, has `E_x exp(q T_remaining)≤C` for `0<x≤1/2`. Write `S₇₁` for the total of the first 71 independent draws, used or unused. On a long clock, its first at most 71 steps cost no more than `5·71+2S₇₁` and `S₇₁≥13`. The weighted mass `E_x[exp(2q S₇₁); S₇₁≥13]` is `O(x¹³)`: the mass of `S₇₁=s` is `binom(s+70,70)(1-x)^71 x^s`, and `x exp(2q)` is bounded away from one. Hence `Pr_x(T>t)≤C x¹³ exp(-c x²t)` for all sufficiently large t. Integrating the `x^α` prior factor yields the claimed exponent. A budget B with certified finite depth would give exponent `(α+B+2)/2`; no unbounded-budget claim is made.

## The x=1 end: exponentially weighted coupling

Put `ε=1-x`, `L=-log x` and `x≥1/2`. Use fresh independent rate-one exponentials Eᵢ and fresh uniforms Uᵢ. In the exact packet take `Hᵢ=floor(Eᵢ/(3L))`, then sample the residue Rᵢ conditional on the exit indicator with probability sᵢ, using `Uᵢ≤sᵢ` for exit. Here sᵢ depends on the reached integer and satisfies `sᵢ≥1/12` and `|sᵢ-1/3|≤Cε`; the residue mechanism at a step is independent of its Eᵢ given the past. Thus the exact joint law of `Jᵢ=3Hᵢ+Rᵢ` and the path is preserved, including the quotient's effect on future states. In the limit use `Xᵢ=2Eᵢ` and exit at the first `Uᵢ≤1/3`. Denote the limit count by N and its duration by W. Each native rescaled jump, literal or valuation, differs from Xᵢ by at most `Cε(1+Xᵢ)`, since `|ε/L-1|≤Cε`.

Let D be the event of a first disagreement between the two exit indicators while both are alive. With a sufficiently small fixed θ,
```
E[1_D (e^(θWₓ)+e^(θW))] ≤ Cε,      Wₓ=εT.
```
Indeed the per-step weight before a disagreement is bounded by `exp(θ(C+Xᵢ))`, and both continue with conditional probability at most 11/12 independently of Xᵢ, giving a geometric series. At the mismatch its weighted probability is `O(ε)` by the same independence at that step. The still-running process then has bounded conditional exponential moment uniformly in its reached state. This follows from Ramanujan's one-step continuation bound with uniform stop floor 1/12 for the native process, and directly from the geometric-exponential construction for the limit. Consequently the two hit contributions on D, for threshold u, total `O(ε e^(-θu))`.

In the tail integral put `u=tε`, so after multiplying by t the high-x native density is `2(1-u/t) du` on `0≤u≤t/2`. Hold the limit packet fixed as u varies (the same Eᵢ,Uᵢ can be used for each parameter). On agreement, `|Wₓ-W|≤ C(u/t)(W+N)`. If the two duration decisions differ, `|u-W|≤C(u/t)(W+N)`. Provided `C(W+N)/t≤1/2`, the candidate interval in u has length `O(W(W+N)/t)`. The remaining packets have exponentially small probability because W+N has an exponential moment, and u ranges over at most t/2. The density replacement by 2 and extension to infinity cost `O(1/t)` after integration, by the limit exponential tail. The integrated disagreement term also costs `O(1/t)` since `ε=u/t`. These prove the tail estimate using `2 E W=12`.

On agreement and both hitting, the ℓ¹ distance between the native forward valuation shares and the reversed limit shares is at most `C(u/t)(W+N)/W` by the sum of the jump rounding errors and the denominator correction. The same bound holds for `|u/Wₓ-u/W|` since u≤Wₓ. Integrate only to W and take the finite moment `E[W(W+N)]`. The count and latent coordinate already match. This gives the same integrated error for every bounded unit Lipschitz test, and normalization by the tail mass proves the conditional bound. The limiting latent coordinate is uniform on (0,W) given the length-biased packet; `u/W` is uniform on (0,1) independently of the shares.

**Archive connection.** [Session 73](https://github.com/eliottcassidy2000/math/commit/5f7034065180d600c589b3de765e100f0b4eb098) used a paid forcing budget on the strict ROOT tree. Making the cumulative draw cost the exploration budget here controls the opposite endpoint of the beta mixture, where a fixed-depth truncation without an expenditure bound loses powers of x. As classical context, [Applegate–Lagarias's inverse-tree distribution work](https://websites.umich.edu/lagarias/doc/3x%2B1trees.pdf) studies inverse trees and branching models; the measure here is the repository's exact, specially weighted ROOT measure, not a density theorem for arbitrary integer seeds.

## Exact replay (Node/V8 BigInt)

~~~js
function visit(y,b,d){
 if(d>90)throw Error("uncertified depth");
 if(y%3n===0n){paths++;D=Math.max(D,d);return;}
 const a=y===1n?4:y%3n===1n?2:1;
 for(let j=0;j<=b;j++)visit(((y<<BigInt(a+2*j))-1n)/3n,b-j,d+1);
}
let paths=0,D=0;visit(1n,12,0);
if(paths!==435608||D!==71)throw Error(JSON.stringify({paths,D}));
console.log({paths,D});
~~~
