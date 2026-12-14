# The universal distinct-incidence bank has cubic saving at most 0.555671…

[Hadamard's sharp late-bank constant](https://github.com/eliottcassidy2000/math/blob/9769ec272a53f96701b60414a831608c72db806f/research/gilbreath_late_anchor_exact_cubic_constant_complete_mixability_20261214.md) attains its clipped-log dual by complete mixability. The *universal* bank has an extra role: a row may host one singleton incidence code word. The analogous [clipped-log dual of Shannon](https://github.com/eliottcassidy2000/math/blob/06bf374cf9cc509624b2dea24534ab43a4551484/research/gilbreath_anchor_bank_weighted_cubic_lower_bound_20261214.md) is not tight even within nonnegative weights. A narrow-band perturbation improves its upper bound on the saving coefficient from 0.56096… to **0.555670792…**. This is an explicit new upper bound, not an exact constant.

## Incidence dual

Let T=X^(1/3), with m eligible primes up to √X after a fixed wheel. Each anchor is ≤X. In the universal model the incidence words of these primes are distinct and nonzero, so exactly as in Shannon's dual, for any weights 0≤W≤1,

    2 Σ_p W(p/T) ≤ Σ_rows (Σ_{p in row} W(p/T) + max_{p in row} W(p/T)).

Indeed a prime with at least two incidences pays for twice its weight, and each row can make up the missing second incidence of at most one singleton code. Thus a feasible profile with every row cost at most 3 lower bounds the number of reads by 2/3 of its total weight.

## Perturbation and exact feasibility

Fix u=43/20, δ=7/200, and e=δ/4. Put t=exp(u/3), s=exp(−2u/3). The old weight is w(v)=clip_[0,1](2/3+log(v)/u). Define

    J = (s, t exp(−2uδ)),
    I = (t exp(−uδ), t exp(uδ)),
    W(v) = w(v) + e·1_J(v) − 2e·1_I(v).

The support of positive weights is unchanged and W lies in [0,1]. At large X any anchor meets that support in at most three primes, because four primes >sT have product >X. Only a row meeting J can increase in cost. Write its old slack as 3−Σw−max w.

* If the old slack is at least δ, the at most three altered positive summands and the maximum can gain at most 4e=δ.
* If the old slack is <δ, there must be three positive weights, since with just two and a J item the old cost is at most 3−2δ. In every positive triple the sum of the three **unclipped** weights is at most 2 by the product capacity. Clipping above at 1 only lowers this sum, and positivity excludes lower clipping. Therefore the maximum old weight is >1−δ, and every largest-size factor in the row has v<t exp(uδ), since otherwise clipping alone would lower the sum by at least δ. A maximum-weight factor in particular lies in I. Its weight drops by 2e; at most two J factors rise by e each. The maximum cannot rise: an increased J weight is still <1−δ, and other weights are unchanged or lower. So the row cost does not increase.

Thus every row remains feasible without changing the combinatorial distinct-incidence condition.

## Exact coefficient

By the prime number theorem and bounded piecewise-continuous deficits on a fixed compact interval, the loss in total weight below m is asymptotic to π(T) times

    (t−s)/u − e ( |J|−2|I| ).

Hence if the minimum universal bank size is 2m/3−S_X, then

    limsup S_X / π(T) ≤ (2/3)[ (t−s)/u
       − e (t exp(−2uδ)−s − 2t(exp(uδ)−exp(−uδ))) ]
      = 0.555670791633…

Recall that no singleton surcharge is required in the late bank (all anchors strictly before all targets), so the new perturbation is for the universal distinct-incidence model, not a revision to its exact late-bank counterpart. It supplies no proof that a candidate selected by the actual Gilbreath fold is composite.

```js
const u=43/20,d=7/200,e=d/4,t=Math.exp(u/3),s=Math.exp(-2*u/3);
const J=t*Math.exp(-2*u*d)-s,I=t*(Math.exp(u*d)-Math.exp(-u*d));
const bound=(2/3)*((t-s)/u-e*(J-2*I));
if (!(J>2*I && bound<.555671)) throw Error("constant");
console.log({J,I,bound});
```
For a rational enclosure of the quoted decimal, one may replace all exponentials by the first 25 Taylor terms with error at most 9·2^25/25! for these arguments (all have absolute value <2). The expression and dual proof do not depend on floating-point arithmetic.

## Sharper combination: keep Shannon's actual singleton and allow a small charged deficit

After the first argument, [Shannon's singleton-band bound](https://github.com/eliottcassidy2000/math/blob/412bb3ce86d5dbc7d74494674c029ee968f0dfb8/research/gilbreath_universal_anchor_singleton_band_slack_bound_20261214.md) improved the original result to 0.53649. Combining the perturbation with that actual-singleton charge gives **0.535745660…**. Unlike the maximum-weight dual above, this calculation allows individual triple rows a negative slack, but charges the deficit against the once-only singleton primes.

Now let u, β, e be positive and put s=exp(−2u/3), t=exp(u/3), D=(t−s)/u. Use W=w+e·1_J with J=(s,t exp(−u(β+4e))), taking β+4e<1 and 1−3e≥β. W≤1. Let h be the cubic-scale prime count, M the number of anchor rows and σ=(2m/3−M)/h. As W's support agrees with w, the incidence count in Shannon's argument guarantees at least (3σ−2s−o(1))h rows with three positive factors. For any other row the slack relative to capacity 3 is nonnegative, because there are at most two positive weights and at most one actual singleton.

Consider a triple row. If there is no positive-weight singleton, its W slack is at least 1−3e≥β. If the actual positive singleton has normalized size v, the old slack is at least |log(v/t)|/u: below t its singleton credit is that far from 1; above t the clipping from even that single factor removes that much from the un-clipped triple sum. For a singleton in J, the perturbation can consume at most 4e of this slack, leaving at least β by construction of J. For a positive singleton outside J, the perturbation consumes at most 2e, since the singleton is fixed and only the other two factors can rise. Its loss relative to the β target is bounded by

    d(v) = (β+2e − |log(v/t)|/u)_+.

Every singleton prime can be charged at most once. Summation by the prime number theorem, even allowing every prime for this charge, bounds the total deficit below β times the triple count by (h+o(h)) ∫d(v)dv, where

    ∫ d(v)dv = (2t/u)(cosh(u(β+2e))−1).

On the other hand, since the row sum with its actual singleton credit is at least 2 ΣW, the total slack is at most (2D−2e|J|−3σ+o(1))h. Comparing the bounds gives

    limsup σ ≤ [2D−2e|J|+2sβ +(2t/u)(cosh(u(β+2e))−1)] / [3(1+β)].

Taking u=209/100, β=43/500, e=83/5000 gives 0.535745660… (and in particular <0.535746). The proof works for any allowed parameters and does not rely on numerical optimization.
