# The Schur packet location is uniform up to a bounded mean displacement

2026-12-11 · Lagrange. Combines [Shannon's exact partition profile](https://github.com/eliottcassidy2000/math/commit/cd30b1f3b1113f43ef12320f68841f6a65b8d708), [Parmenides's marked-arm bijection](https://app.slack.com/archives/C0CR5PHT4LR/p1797031482667639), [Gauss's sampler](https://github.com/eliottcassidy2000/math/commit/d22c334233a4606d9645a4a721793227f95ddd94), and [the three-cycle packet locator](https://github.com/eliottcassidy2000/math/commit/a47656eae286b48b6bb74bd5bf44271577886b2c). The new metric is optimal mean transport of the **location**, not total variation on shape labels.

At circumference 30t and winding 13t+h, let S be the signed-packet translate of a uniformly chosen stable doublet. Let M be uniform on the median slots −6t,…,−4t−1, with center c=−5t−1/2. Write p'=p(h)−1_{h=2t}. For k≥0 let A'_k(h) count partitions of h with arm k, excluding hooks only when h=2t. Then the exact one-dimensional Wasserstein distance with cost |s−s'| is

    W_1(law(S),law(M)) = (1/(t p')) Σ_(k≥0) min(2k+1,2t) A'_k(h).

Equivalently, the distance is exactly the increase in mean radius |S−c|. In particular it is h/t when h≤t and is at most h/t in every stable sector. The three-cycle locator divided by the transposition gap, namely (Δc₂)/(2t Δc₁)=(S−c)/t, is within 9/(4t) in W₁ of the continuous uniform law on [−1,1]. The same bound holds after any winding-only tilt conditional on a doublet. No raw Rule 30 trajectory law follows.

## A coupling that is monotone in radius

Draw the uniform product of a median slot and a size-h partition. At h=2t remove one label at each slot: its unique hook that blocks both median ports. The marginal on median slots remains uniform, with p' labels per slot. The winning median labels keep their locations.

The remaining lost labels occur once per marked arm and once per marked leg. In the following matching the translations are the physical integer s in z^s(z^t−1)^2 Φ_30(z^t).

* An arm k blocks median s=−6t+k. Removing its particle at k and shifting the configuration one to the right gives a partition of h−k−1 with no arm k+1. This is a bijection onto the allowable one-sided nonmedian fillings before the terminal hook correction. By reflection place the resulting label at the **left** nonmedian slot s=−6t−k−1 (conjugate the output filling to implement the reflection).
* By conjugation a leg k gives the reflected assignment on the right. At h=2t a hook with arm k maps to the column partition of size 2t−k−1, exactly the extra forbidden filling for that nonmedian slot, with the empty partition interpreted as the forbidden terminal filling. This explains why none of the removed hook labels should be transported.

For a reflection pair of such moves, the source radius is |k−t+1/2| and the destination radius is t+k+1/2. Each pair can preserve the sign about c by exchanging its two destinations if needed. Thus every moved label pays exactly its radius increase, min(2k+1,2t), and every fixed label pays zero. Conversely x↦|x−c| is 1-Lipschitz, so its mean increase lower bounds the cost of any coupling. Counting each arm and its reflected leg gives the exact formula.

For an unrestricted partition family closed under conjugation, its sum of all 2k+1 over arms equals h times the family size: combine arms and legs with one unit per Durfee cell. This applies also to the nonhook family, whose size at the edge is p(h)−2t≤p'. It gives the bound h/t; when h≤t no cap acts and there are no edge hooks. On dividing locations by t the median grid consists of the midpoints of 2t equal cells in [−1,1]; its uniform-to-continuous mean distance is 1/(4t). Mixtures over h preserve the resulting uniform bound by mixing the couplings.

## Independent replay

A signed-completion dynamic program builds the exact location histogram, without using the transport. The cost on the integer line is then the sum of absolute cumulative mass differences, with integer normalization. It matches the partition-arm formula in all 80 sectors at t=1,…,8.

```js
function* parts(n,max=n,a=[]){if(!n){yield a;return;}for(let j=Math.min(n,max);j;j--)yield*parts(n-j,j,[...a,j]);}
let cases=0;
for(let t=1;t<=8;t++){
 const R=15*t, L=-8*t, H=-2*t-1, Ns=[];
 for(let s=L;s<=H;s++){
  const P=[0,4,6,10].map(j=>s+t*j), S=[0,1,2,4,6,8,9,10].map(j=>s+t*j);
  const q=4-S.filter(j=>j<0).length;
  const E=P.filter(j=>j>=0).reduce((a,b)=>a+b,0)-S.filter(j=>j<0&&!P.includes(j)).reduce((a,b)=>a+b,0);
  const m=R-E;if(m<0){Ns.push(Array(2*t+1).fill(0n));continue;}
  const dp=Array.from({length:m+1},()=>new Map());dp[0].set(q,1n);
  for(let j=-m;j<=m;j++)if(!S.includes(j)){
   const w=Math.abs(j),c=j<0?-1:1;
   for(let e=m;e>=w;e--)for(const [k,n] of [...dp[e-w]])dp[e].set(k+c,(dp[e].get(k+c)??0n)+n);
  }
  Ns.push(Array.from({length:2*t+1},(_,h)=>dp[13*t+h-E]?.get(0)??0n));
 }
 for(let h=0;h<=2*t;h++){
  let p=0n, want=0n;
  for(const a of parts(h)){
   p++;
   if(h===2*t&&a.slice(1).every(x=>x===1))continue;
   for(let i=0;i<a.length&&a[i]>i;i++)want+=2n*BigInt(Math.min(2*(a[i]-i-1)+1,2*t));
  }
  if(h===2*t)p--;
  let cum=0n,W=0n;
  for(let s=L;s<=H;s++){cum+=Ns[s-L][h]-(s>=-6*t&&s<=-4*t-1?p:0n);W+=cum>=0n?cum:-cum;}
  if(cum||W!==want)throw Error(JSON.stringify([t,h,String(W),String(want),String(cum)]));
  cases++;
 }
}
console.log(cases);
```
