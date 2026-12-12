# Erdős #592: even a fixed ranked grid of split labels loses to a finite cutoff

The smallest unresolved target is the triangle relation at α=ω^(ω³), not the finite Chang number. The [problem record](https://www.erdosproblems.com/latex/592) formulates the classification in the form α=ω^(ω^γ); [Schipperus's paper](https://doi.org/10.1016/j.apal.2009.12.007) is the primary two-summand positive result. The 3 here is in the innermost exponent, not the width or prospective number of vertices of a finite obstruction. The supplied arXiv upload [2506.24088v2](https://arxiv.org/abs/2506.24088v2) is Brittenham–Hermiller's paper on unknotting under connected sum; it does not supply the Chang or Fibonacci-torus derivation. For the latter, the repo source is [the period-five Collatz torus result](../../01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md).

[Heraclitus](https://github.com/eliottcassidy2000/math/commit/e4cfef3984f1f9d52e192cfea0db14fedf6e677d) gives a cutoff for the old unmarked tower checker. A natural repair is to restore the three coordinate tiers on the largest disagreements, but to ask only whether the **set** of such labels contains a fixed ranked branching grid. This note rules out that repair too. At m=3, the binary rank-sensitive version already fails as a negative-witness filter at (s,c)=(5,2).

## Why the ranked probe is unavoidable in a full ordinal set

Use [THM-460](../../01-canon/theorems/THM-460-rank-k-miniature-bridge.md)'s representation: finite-support functions on lexicographically ordered N^m with natural coefficients, compared at the largest disagreement. Write D(X) for the set of largest-disagreement coordinates of all distinct pairs in X. Projection onto D(X) is an order embedding, since it retains the largest disagreement of every pair. If X has type ω^(ω^m), D(X) must have type ω^m: otherwise the space of finite-support functions on D(X) has the strictly smaller type ω^otp(D(X)). A full-type subset of N^m contains a t-branching prefix grid of height m for every finite t. At each level recursively choose t fibers of full remaining type (there are infinitely many), ending at singletons. This is a tree grid: later coordinate choices may depend on their prefix, so no Cartesian product assertion is needed.

One can select both endpoints of one witnessing pair per split label; the resulting finite certificate occupies at most 2t^m vertices of X. At m=3,t=2 it sees two distinct first coordinates, so it cannot be copied into a single first-coordinate slice by a relabeling that preserves tiers. This is genuinely rank-sensitive, unlike pure ordering of the finitely many split positions.

## Sharp finite extremum before triangle-freeness

In A(m;s,c)=[c]^([s]^m), with c≥2, put
```
F_m = s^m − (s−t+1)^m,       B = c^F_m.
```
**Exactly B vertices** can avoid the t-grid in D(X). For the upper bound, a set of labels without a grid has at most t−1 top fibers containing a grid of depth m−1. Those fibers have at most s^(m−1) labels each, while the others have at most F_(m−1). Thus F_m≤(t−1)s^(m−1)+(s−t+1)F_(m−1), with F_0=0. Equality is achieved by taking t−1 full fibers, then taking an extremizer recursively in each remaining fiber. Projection therefore gives |X|≤c^F_m. Conversely set all coordinates outside such a maximizing label set to zero and vary the other digits freely. Its split-label set is exactly the chosen set (use two vectors differing in just one digit), proving sharpness. More generally with widths s_i and demands t_i by tier, the exact label cap is product(s_i)−product(s_i−t_i+1), by the same induction.

## The cutoff and what it excludes

In a triangle-free graph, if every independent set has size ≤B, every vertex has degree ≤B. Greedy coloring gives at most B+1 colors, hence the graph has at most B(B+1) vertices. In our board, whenever c^(s^m)>B(B+1), there is consequently an independent X whose D(X) contains the entire ranked grid. For fixed m,t,c this holds once s is large because F_m=O_(m,t)(s^(m−1)). At (m,t,s,c)=(3,2,5,2) the exponent cap is 61, and 2^125>2^61(2^61+1). This bound is sufficient, not a claim that 5 is the earliest cutoff.

Thus storing the ordinal tiers is necessary for many formulations, but a fixed test that keeps just aggregate split-label occupancy still cannot produce a triangle-free graph killing all such probes. The proof applies more broadly to any label-only test whose largest avoiding subset of [s]^m has size o(s^m). The missing ingredient is incidence between vertices and splits: for example, which subtrees are simultaneously present below different splits and which endpoints are shared. The bound does not apply to an arbitrary leaf-tied, parameter-growing grammar, and does not decide even the smallest case of #592.

The five exact label-board censuses below check 66,820 subsets. The result contrasts with the [weighted row-sum matrix test](ramanujan_apex_saturated_pair_27_integer_design_20261212.md): named coordinate marginals there force a design only because the four-contact products keep incidence in a single row. Aggregating split labels across unrelated pairs here discards exactly that kind of information.

```js
let checked=0;
for(const [s,m,t] of [[2,1,2],[3,2,2],[3,2,3],[2,3,2],[2,4,2]]){
 const L=s**m;
 function grid(x,h){if(!h)return x===1;let hits=0;const w=s**(h-1),b=(1<<w)-1;
  for(let i=0;i<s;i++)if(grid((x>>(i*w))&b,h-1))hits++;
  return hits>=t;
 }
 let best=0;
 for(let x=0;x<(1<<L);x++){
  if(!grid(x,m))best=Math.max(best,x.toString(2).replaceAll("0","").length); checked++;
 }
 if(best!==L-(s-t+1)**m)throw Error([s,m,t,best]);
}
if(checked!==66820)throw Error(checked);
const N=2n**125n,B=2n**61n;
if(N<=B*(B+1n))throw Error("rank-three cutoff");
```
