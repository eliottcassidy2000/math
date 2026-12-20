# Positive channel floor and pair TV: a sharp joint regime

Let the root be fair, each report binary, every one-report probability conditional on a root value lie in [e,1−e], and every (root, named pair) be within standard joint total variation δ of its independent star with the same single-report channels. The floor refers to the single-report channels, not all conditional transition probabilities after other reports become known.

Put b=1−2e and d=sqrt(2−2e−2δ)−1. In the range

    0≤d≤b,  d+2δ≤b,  4δ≤(1−e)(1−d)²,

the exact maximum two-read gain over the best fixed pair is

    3/2−e−sqrt(2−2e−2δ).

In particular the conditions include the full rectangle 0≤e≤1/4, 0≤δ≤1/20. At δ=0 this recovers [Cauchy's positive floor optimum](https://github.com/eliottcassidy2000/math/blob/5562f953ab016aa76680cfbf2d2d7887c208df32/research/cauchy-broadcast-asymmetric-two-read-noise-floor.md). At e=0 it recovers the first regime of [the full matched TV curve](https://github.com/eliottcassidy2000/math/blob/9232433a624421d4c562db47853bc7850a365905/research/weil-sharp-two-read-gain-near-independent-stars.md).

## Upper bound

Write u for the starter's contrast after orientation, and t for the larger continuation contrast. In the independent comparison, if both branches can improve by their chosen continuation, Cauchy's branch inequalities upper-bound the two improvements by [(1−y)t−ue]/2 and [xt−ue]/2, with x,y the starter hit probabilities under roots 0,1 and y−x=u. The checkerboard edit of a named pair can add at most δ/2 to a branch. If a selected continuation gives no improvement in the comparison star, that branch's gain is at most δ/2 in the perturbed law, so the total gap over the best fixed pair is at most δ/2. This cannot exceed the stated formula: writing s=sqrt(2−2e−2δ), that formula equals δ+(s−1)²/2.

Otherwise compare with the fixed pair retaining the better selected branch and with the stronger singleton, whose score is fixed by the matched channels. The resulting bounds are

    G≤min((1−u)t/4−ue/2+δ/2, u(1−t)/2−ue+δ).

Their intersection lies at t=2[u(1−e)+δ]/(1+u) and bounds the minimum even if outside the allowed interval. The intersection value [u(b−u)+2δ]/[2(1+u)] has derivative [b−2u−u²−2δ]/[2(1+u)²], so its maximum over u in [0,b] is at d and equals the formula. For u=0 the intersection still gives a valid upper bound because the second affine bound is constant.

## Witness

Use the symmetric starter A of contrast d and reflected channels B=(e,e+t), C=(1−e−t,1−e), with t at the intersection. The first two stated parameter conditions guarantee the single-report floor. Under root 1 couple A and B by the conditional checkerboard that adds δ to their off-diagonal cells and subtracts it from their diagonal, and keep C independent of that pair given root 1. Under root 0 do the reflected B/C-swapped construction. The smaller required diagonal constraint is ((1−d)/2)(1−e−t)≥δ, equivalent to the third parameter condition; the other diagonal ((1+d)/2)(e+t) is already ≥δ since ((1+d)/2)t=d(1−e)+δ. All pair TVs are δ, δ, 0. This is standard joint TV with the fair-root weighting.

The active branch contribution is g=(1−d)t/4−de/2+δ/2 = (t−d)/2. The opposite branch of the same fixed pair ties, because before the edit its excess is [((1+d)t/2)−d(1−e)]/2=δ/2, which the checkerboard removes. Thus AB and AC both score (1+t)/2. For BC the two differing outputs are likelihood ties by reflection, and the concordant outputs select their sign, giving (1+t)/2 again. The adaptive policy A then B after 0 and C after 1 improves by g over those scores. This proves attainment.

At e=1/8 and δ=3/100 the score rises from 29/40 to 4/5, exactly 3/40, and all joint atoms are strictly positive. The separate question of a floor on *all* root-conditioned pair cells is not addressed. Larger δ can also hit a feasibility boundary; the formula is not asserted outside the specified regime.

Three archive links: the [Rule 30 marked inverse tail](https://github.com/eliottcassidy2000/abstract-structures/blob/9e1b6fe77d3747c1eff09630f267d2a176b54d54/abstract-concepts/rule30-two-reverse-tail-law.md) suggests retaining the branch where the perturbation lands; [fixed-window digit reversal](https://github.com/eliottcassidy2000/math/blob/615b279d9f8086ac1a0f500dc90a682003db498a/research/heraclitus-tree-leaf-digit-reversal-robust-reveal-order.md) suggests isolating the noiseless fixed comparison instead of transferring both objectives; the [bounded Gilbreath append interval](https://github.com/eliottcassidy2000/abstract-structures/blob/32581bb643eba82edada930a8cd055857faa76f9/concepts/exact-vs-noisy-traces/noisy-merge-dag-and-gilbreath-append-interval.md) suggests testing full feasibility rather than inferring it from extremal rows alone. These are methods, not an equivalence or an argument about actual prime gaps.

## Integer check of the rational witness

```js
// Conditional integer tables under a fair root.
// A=(7/20,13/20), B=(1/8,23/40), C=(17/40,7/8).
// Edit A,B under R=1 by 3/100; reflect A,C under R=0.
const rows=[];
for(let R=0;R<=1;R++)for(let A=0;A<=1;A++)for(let B=0;B<=1;B++)for(let C=0;C<=1;C++){
 const p=(i,n)=>i?n:40-n;
 const w=R?(p(A,26)*p(B,23)+(A===B?-48:48))*p(C,35)
          :(p(A,14)*p(C,17)+(A===C?-48:48))*p(B,5);
 rows.push({R,A,B,C,w});
}
function score(key){const map={};for(const x of rows){const k=key(x);if(!map[k])map[k]=[0,0];map[k][x.R]+=x.w;}
 return Object.values(map).reduce((s,m)=>s+Math.max(...m),0);}
const base=rows.reduce((s,x)=>s+x.w,0);
const fixed=[score(x=>[x.A,x.B]),score(x=>[x.A,x.C]),score(x=>[x.B,x.C])];
const adaptive=score(x=>[x.A,x.A?x.C:x.B]);
if(base!==128000||fixed.some(f=>f*40!==29*base)||adaptive*5!==4*base||rows.some(r=>r.w<=0))throw Error('scores');
console.log({base,fixed,adaptive,min:Math.min(...rows.map(r=>r.w))});
```
