# Weighted two-wing certificate excludes the near-doubling band below 2

2026-12-26. Continues the [exact doubling two-wing capacity](https://github.com/eliottcassidy2000/each-problem/commit/338526db461b18e8673433eba805c24af0fe556b), its [centered phase filter](https://github.com/eliottcassidy2000/each-problem/commit/05a554905160023ce11f28c3d9409daa7a57405d), and the [piecewise affine endpoint sweep](https://github.com/eliottcassidy2000/each-problem/commit/3d926cf25f4d6d28d96bf38db8057ea00b0495c2). Radius 1/14, c safe gap normalized z∈[-3/7,3/7]. Assume six larger distinct actual integer-speed danger combs cover the complete gap, and s=d/c is the least larger ratio. The following is a necessary condition on this restricted cover, not unrestricted LRC.

**Result.** Every such six-comb cover requires

    s < 17024/8739 = 1.9480489758... < 2.

For s≥19/10, writing u=||s(k+1/2)|| in the source gap-index phase, it also requires

    61s/1960 + (s−2)/28 ≤ u < (563−270s)/630.

The improvements are from a nonuniform nonnegative witness density, not summing pairwise overlaps twice.

## 1. Weighted capacity on two wings

Let W=[−120,−10]/280 ∪ [10,120]/280. Define the symmetric nonnegative weight

    w(z)=1_W(z)
       + (1/2) 1_{[23,29]/280 ∪ [−29,−23]/280}(z)
       + (1/4) 1_{[54,58]/280 ∪ [−58,−54]/280}(z).

Its total mass is 57/70. For every r≥19/10 and every phase φ, the weighted measure of a danger comb is bounded by

    ∫ w(z) 1[||r z+φ||<1/14] dz ≤ 307/1960.          (1)

For r≥12, the periodic centered primitive has oscillation p(1−p)=6/49 for p=1/7. Each interval's discrepancy is at most 6/(49r). Summing the six weighted intervals gives bound

    (57/70)/7+12(1+1/2+1/4)/(49r)
    ≤149/980 <307/1960.

(At r=12 the left side is 149/980 exactly.) For r in [19/10,12], same exact endpoint method as the unweighted wing lemma: at fixed ratio a maximum of the weighted piecewise-linear phase function occurs with a comb endpoint aligned to one of the twelve weight endpoints. Along each anchored phase branch φ=±1/14−r j/280, the weighted length in slope-scaled coordinates is affine between endpoint crossings. Hence the normalized length, affine divided by r, is monotone or constant on each interval. Only ratios (280m+e)/(i−j), i≠j and e∈{−40,0,40}, or the two range endpoints, need be tested. Since |i−j|≤240 and r≤12, the tested |m|≤12 covers every crossing. At the checked ratios, |m|≤14 covers every arc that can meet either wing.

The exact integer replay below gives 247 ratios, 5928 anchored phase tests and eight equality witnesses (slopes 560/143 and 280/143). The positive factor4 scales weights to integers. No sampled phase approximation or floating tolerance enters.

```js
const D=280,R=12,
 ints=[[-120,-10,4],[10,120,4],[-29,-23,2],[23,29,2],[-58,-54,1],[54,58,1]],
 J=[...new Set(ints.flatMap(x=>x.slice(0,2)))],
 gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let slopes=new Map;
function add(p,q){
 if(q<0){p=-p;q=-q}
 if(!q||10*p<19*q||p>R*q)return;
 let g=gcd(p,q);slopes.set(p/g+"/"+q/g,[p/g,q/g])
}
add(19,10);add(R,1);
for(let i of J)for(let j of J)if(i!==j)
 for(let m=-12;m<=12;m++)for(let e of [-40,0,40])add(D*m+e,i-j);
let hits=[],checks=0;
for(let [p,q]of slopes.values())for(let j of J)for(let eps of [-1,1]){
 let phi=eps*20*q-p*j,S=0;
 for(let[a,b,w]of ints)for(let m=-14;m<=14;m++){
  let C=D*q*m-phi;
  S+=w*Math.max(0,Math.min(p*b,C+20*q)-Math.max(p*a,C-20*q))
 }
 if(1960*S>307*4*D*p)throw Error("bound");
 if(1960*S===307*4*D*p)hits.push([p,q,j,eps]);checks++
}
if(slopes.size!==247||checks!==5928||hits.length!==8)throw Error("replay");
console.log(hits)
```

## 2. Transfer to actual least larger comb and ratio cap

For s≥19/10 the previously proved centered survivor inequality is u<(563−270s)/630. It guarantees that the d-comb has at most one danger component meeting the original gap (since u+3s/7<563/630<13/14). Its furthest distance from zero is at most

    (u+1/14)/s < (608−270s)/(630s)
                 ≤95/1197 <23/280.

Thus it never reaches either of the added-weight intervals. Its weighted contribution equals its ordinary length on W. The other five larger combs can pay at most 5·307/1960 of the weighted total 57/70. The least comb must therefore cover at least

    57/70−1535/1960=61/1960

on W. Its contribution there is bounded by max(0,Δ+u/s)+max(0,Δ−u/s), with Δ=1/(14s)−1/28 as in the unweighted theorem. Since 2Δ≤1/266<61/1960, the required contribution forces Δ+u/s≥61/1960. Multiply by s and combine with the strict centered upper bound:

    s(61/1960+1/28+270/630) < 563/630+2/28,
    s < (304/315)/(971/1960) = 17024/8739.

If s<19/10 the claimed final upper bound holds automatically. At exact doubling the weighted uncovered mass is at least61/1960. Since w≤3/2 on its support, ordinary uncovered mass is at least61/2940 of normalized gap (the elementary weight-to-length bound), versus the earlier 1/154. These are measure certificates even allowing arbitrary independent phases for the five larger combs, so the actual named phase constraint only strengthens the obstruction.

Archive lenses: [stacked doubling conditions](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/hypotheses/HYP-2920-lrc14-ap-gw-common-condition-stack.md), [fixed-window weighted contact](https://github.com/eliottcassidy2000/math/commit/865bf61b3054fef470ebaa1e17116de9aef58170), and [pair-sum rulers](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-1002-pair-sum-denominator-bound-and-the-bounded-gap-case.md). The high-density comb at the previous optimum nearly spends its budget on outer/inner teeth, so extra weight placed in the actual untouched bands prices a different physical portion rather than recharging a shared overlap. Ratios below the new cap and full lonely-runner coverage remain open.