# The finite-depth Rule 126 plateau is uniform in a growing outlier budget

2026-12-19. [Euler proves exact saturation for each fixed outlier count](https://github.com/eliottcassidy2000/math/blob/cdc14a6c4a145956234409c0a948de28c3cc2ee8/research/euler-rule126-exact-local-saturation-and-bank-census.md). The same optimal banks and the same exact active triple hold **uniformly for growing e whenever N−2e is sufficiently large**. In particular e can be a fixed positive fraction of N below one half, or approach N/2 with N−2e tending to infinity. The conclusion is for the infinitesimal weighted envelope, not nonlinear finite-noise error or the actual Rule 126 orbit.

Take unnormalized weights W_D(i)=(D−i+b)²r^i, with b in a fixed compact interval and only depths with D−i+b≥c>0 allowed. Let G_D denote the corresponding triple cost. The active triple at deepest depth N is {2e,2e+1,2e+6}. A bank with at least 2e+4 reads is optimal iff it contains the prefix {0,…,2e+1}, the site 2e+6, and at least one of the six earlier one-spare additions shifted by s=2e−2.

**Uniform necessity.** Write D=N−s. Translation by s multiplies every triple cost by exactly r^s with residual depth D. Remove the smallest 2e bank offsets. After the shift all surviving offsets are ≥2. For this residual problem all comparisons with the candidate {2,3,8} become strict beyond a single D₀ independent of e: the [rational strict comparisons](https://github.com/eliottcassidy2000/math/blob/477f5ed06dd1911cff84f22d990d08dcff108950/research/rule126-spare-depth-plateau-all-fixed-budgets.md) persist on each fixed finite range after dividing weights by D². The range can be uniformly truncated: a triple using largest offset i has cost divided by D² at least ((D−i+b)/D)²r^i/i². For i≤D/2 this grows with i outside a fixed range up to a constant factor; for i>D/2 it tends to infinity uniformly, by the positive allowed depth floor and i≤D+O(1). Thus equality forces the prefix and shifted active triple as in the limiting proof. Removing the first s offsets and then shifted offsets 0 and 8 gives the same strict test forcing at least one of the six additions. This entire comparison lives in the residual chart at D.

**Uniform sufficiency.** Start with a winning six-site bank at residual depth D, where its exact cost is G_D(8,3,2) for D≥D₀ by its finite strict comparisons. Iterate one step: shift the existing bank by one and prepend 0 while changing depth d to d+1. The old four-shared-set cost multiplies by exactly r. All used offsets lie at depths at least D−11, so their weights W_(d+1)(i) are strictly increasing in i once D₀ is large, uniformly in how many prepend steps have been made: W(i+1)/W(i)=r(1−1/(d+1−i+b))².

For a new shared set {i,j,k,0}, i>j>k, if k≥2 replace 0 by the old site 1. Each triple is unchanged or dearer under that replacement, since increasing its smallest offset reduces both relevant distances and increases its weight. If k=1,j≥3 compare to the old shared set {i,j,2,1} replacing (1,0) by (2,1). Corresponding triples again do not get cheaper: for triples with both small offsets each distance to the largest shrinks and their mutual distance stays one. Finally for k=1,j=2 the new set admits {2,1,0}. Its cost is smaller than the translated old optimum throughout the induction. In fact for t≥1 prepends, its cost at depth D+t divided by the old optimum r^t G_D(8,3,2) is at most

    [G_D(2,1,0)/G_D(8,3,2)] · (1+t/(D−2+b))² r^(−t).

For D large the last factor decreases in integer t≥1 (the ratio of consecutive factors is at most r^(−1)(1+1/(D−2+b))²<1). At t=1 the full bound tends uniformly to G(2,1,0)/(r G(8,3,2))<1. Thus one residual cutoff suffices for every prepend. After exactly s prepends the bank has the required 2e+4 sites and cost r^s G_D(8,3,2). Extra reads cannot worsen that cost. This proves the optimum and uniform classification without taking e fixed.

## Explicit buffer 449 when legal shifted depths are at least eight

For comparison with the [independent 4,096-buffer certificate](https://github.com/eliottcassidy2000/math/blob/c2745b5fffaa82a6af1437d4ec12ff6de39de39a/research/rule126-outlier-plateau-uniform-finite-depth.md), the residual shifted depth T=N−2e+2+b only needs to be **451**. Thus N+b−2e≥449 suffices under the same rule that every probe have shifted depth at least eight. No claim of sharpness for 449 is made.

Expand every triple polynomial in T=451+y. Its raw coefficients are positive, so bounding r rationally at each endpoint bounds every coefficient. The replay checks every coefficient comparison against the active {2,3,8}, preserving all 50 strict cheaper triples and 235 strict dearer triples among offsets 0 through 12 (plus the active triple). For offsets 13 to 16 use the single largest term with factor (1−i/451)². For 17≤i≤T/2 it is bounded below by r^i/(4i²), increasing and already large enough at 17. For i>T/2 use 64r^(T/2)/T⁴, increasing from T=451 because log r>0.4, and use exponent 225 for its rational check at the starting point. The exceptional prepend costs at most G(2,1,0)·(452/443)²/r relative to the lower coefficient G(8,3,2); the last check compares them. Further prepends only decrease this ratio, as above. All needed comparisons therefore hold on the entire half-line, not just at integer sample depths.

```js
(() => {
const B=100000n,L=163203n,U=163205n,Q=451n;
function terms(i,j,k,r){
 i=BigInt(i);j=BigInt(j);k=BigInt(k);
 const a=i-j,b=j-k,c=i-k, n=[i,j,k], p=[b*r**i,c*r**j*B**(i-j),a*r**k*B**(i-k)];
 return [[0,1,2].map(q=>p.reduce((v,w,a)=>{const d=Q-n[a];return v+w*(q===0?d*d:q===1?2n*d:1n)},0n)),a*b*c*B**i];
}
const gt=([x,a],[y,b])=>x.every((v,j)=>v*b>y[j]*a);
const lo=terms(8,3,2,L),hi=terms(8,3,2,U);
let better=0,worse=0;
for(let i=2;i<=12;i++)for(let j=1;j<i;j++)for(let k=0;k<j;k++){
 if(i===8&&j===3&&k===2)continue;
 if(gt(terms(i,j,k,L),hi))worse++;
 else if(gt(lo,terms(i,j,k,U)))better++;
 else throw Error([i,j,k]);
}
const last=hi[0][2],den=hi[1];
for(let i=13n;i<17n;i++)if((Q-i)**2n*L**i*den<=Q**2n*i**2n*B**i*last)throw Error("mid");
if(L**17n*den<=4n*17n**2n*B**17n*last||L*17n**2n<=B*18n**2n)throw Error("half");
if(64n*L**225n*den<=Q**4n*B**225n*last)throw Error("tail");
if(better!==50||worse!==235)throw Error("wrong strict-sign count");
const [E,e]=terms(2,1,0,U);
if(E[2]*452n**2n*lo[1]*B>=e*443n**2n*lo[0][2]*L)throw Error("prepend exceptional triple");
return {better,worse};
})();
```
