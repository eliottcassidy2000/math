# Two-fold Gilbreath collisions distinguish exponential gaps from fair signs

The [exact two-fold collision classification](https://github.com/eliottcassidy2000/math/blob/88ffba585a590a5ab49b64a31c1cf3e33b26d5e1/research/gilbreath_threshold_sweep_exact_two_fold_skip_collision_20261215.md) counts turns in rows zero and one and five-site skips in row zero. Under independent exponential gaps these have respective probabilities **2/3, 11/18 and 4/15**. In particular, independent gaps do **not** make the sign rows independent or even give the fair-sign model's turn rate of 1/2.

For an N-entry tape of independent exponential gaps, N≥4, the expected generic rank defect of one joint threshold sweep through two folds is therefore
```
(2/3)(N−2) + (11/18)(N−3) + (4/15)(N−4).
```
The linear coefficient is 139/90, versus 9/8 under independent fair chamber signs. In that model each turn costs probability 1/2. A skip first requires two disjoint turns (probability 1/4); after fixing those first-row signs, the two independent next-row signs determine the signs of c−a and e−c, so the remaining turn costs another 1/2. Generic rank equals the numerical rank almost surely here: a finite union of accidental hyperplanes has probability zero.

## The three terms

A strict turn means the middle value is outside the interval spanned by its neighbors. For three independent continuous entries its probability is 2/3 by exchangeability.

For four independent rate-one exponentials a,b,c,d, set X=|a−b|, Y=|b−c|, Z=|c−d|. The event that Y turns is invariant under reversing the tuple, so condition on c≥b and write b=s,c=s+t. Then s and t are independent exponentials of rates 2 and 1. Given s,t, X and Z are independent and their probabilities of being below Y=t are
```
L=exp(−max(0,s−t))−exp(−s−t),  R=exp(−s)(1−exp(−2t)).
```
The turn probability is E[1−L−R+2LR]. Integrating the two exponentials gives E L=5/9 and E R=4/9. For E LR, split the first term in L at s=t: its contributions are 7/18 and 1/24, respectively. The subtracted term contributes 1/8. Thus E LR=11/36 and the turn probability is 11/18. This is a magnitude calculation, not obtained from the rank order of the four original inputs.

For a five-site skip, the first and last triples must turn and the triple consisting of the two endpoints and the middle site must turn. This event depends only on ranks, so it has the same probability for **every iid continuous gap law**, not just the exponential. Transform to uniforms and condition on the middle site being z. For the case a<z<e the two outer-turn probabilities are 1−(z−a) and 1−(e−z); the reverse orientation has the same integrated contribution. Consequently the skip rate is
```
2 ∫_0^1 (z−z²/2) ((1−z)−(1−z)²/2) dz = 4/15.
```
This also counts exactly 32 of the 120 strict rank orders. It is a count of skip identities; it does not count every numerical equality at those endpoints.

## Transfer and a finite prime control

If the **prime-centered** rescaled point process at a uniform starting prime in [X,2X] converges to a unit-rate Poisson process on its right, these three probabilities are the limiting local structural-collision densities for consecutive prime gaps. Under that explicitly stated hypothesis, the next five normalized gaps converge to iid exponentials and all the chamber boundaries have measure zero. Factorial moments for disjoint intervals, with the starting prime included as an extra tuple coordinate, are the relevant route from a uniform Hardy–Littlewood hypothesis. [Gallagher's original short-interval paper](https://www.cambridge.org/core/journals/mathematika/article/on-the-distribution-of-primes-in-short-intervals/DCE557AC8750333E68426FCEEC11858C) proves a conditional Poisson interval-count theorem; the single-interval marginal by itself is not an anchored, joint gap law. No unconditional convergence or growing-depth estimate is used.

A sieve through 5,000,000 finds 348,508 full five-gap windows. Respectively 222,679, 169,919 and 69,029 satisfy the three strict tests (0.638949, 0.487561 and 0.198070). In 22,910, 82,954 and 53,961 windows respectively the test is not decided by strict adjacent comparisons alone, because of relevant ties; the last category excludes windows already ruled out by a nonturn. Those tie counts are not all resolvable as turns. The finite census is not a trend estimate or a test of independence; in particular lattice ties at these scales matter. The [archived singular-series switch test](https://github.com/eliottcassidy2000/math/blob/d812fff5a68e03a8f6046ae17a357de0393342bc/research/gilbreath_three_switch_singular_series_cubic_interaction_20261213.md) gives a separate exact warning against inferring independence from unshared local supports.

The [conditional gap model](https://www.cambridge.org/core/journals/mathematika/article/on-the-distribution-of-primes-in-short-intervals/DCE557AC8750333E68426FCEEC11858C), the [fair-sign renewal model](https://github.com/eliottcassidy2000/math/blob/ff5f30a933f411d71da390036439ed49238bdc82/research/gilbreath_uniform_chamber_all_depth_rank_defect_renewal_and_concentration_20261215.md), and the [prime-2 wall](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/README.md) are three different objects. These calculations do not resolve the wall, uniform divisibility runs, or a Cramér-scale maximum-gap bound.

## Exact finite replay

```js
const N=5000000,c=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!c[i])for(let j=i*i;j<=N;j+=i)c[j]=1;
const p=[];for(let i=2;i<=N;i++)if(!c[i])p.push(i);
const g=p.slice(1).map((v,i)=>v-p[i]),d=g.slice(1).map((v,i)=>Math.abs(v-g[i]));
const tr=(a,b,c)=>a===b||b===c?null:(b<Math.min(a,c)||b>Math.max(a,c));
let yes=[0,0,0],tie=[0,0,0];
for(let i=0;i+4<g.length;i++){
 const a=tr(g[i],g[i+1],g[i+2]),b=tr(d[i],d[i+1],d[i+2]);
 const s=[a,tr(g[i+2],g[i+3],g[i+4]),tr(g[i],g[i+2],g[i+4])];
 for(const [j,k] of [a,b,s.includes(false)?false:s.includes(null)?null:true].entries()){
  if(k===null)tie[j]++;else if(k)yes[j]++;
 }
}
console.log({windows:g.length-4,yes,tie});
```
