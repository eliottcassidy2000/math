# Prospective two-class ceilings for the genuine Gilbreath right edge

Extend the [depth-64 census through two million](https://github.com/eliottcassidy2000/math/blob/82851db017a2a1450682e29dd9b3697f31dc5c8a/research/weil-gilbreath-genuine-shallow-reset-census-two-million.md). It priced a *retrospective* cap equal to the larger of the actual next half-gap and all first 64 center values. A fixed fold word acts on any trial interval [0,c], even if a center is larger than c. This permits a sharper cap which is known before the next prime is read.

For a retained prefix, let R_m be the largest integer c>=1 for which the image of [0,c] under its first m right-edge folds has width one. The image sets are intervals and are nested as c increases. The width cannot be zero because each fold preserves the distinction between opposite parities. If S is the sum of those centers, at c=2S+2 the top address follows the unsigned right branch all the way and reaches S+2, while address zero never exceeds the largest center (or zero if all are zero). Thus R_m is well-defined and binary search finds it using only the recorded prefix. If the actual next half-gap is no greater than R_m, its terminal apex equals that of gap 0 or gap 2 according to its even-gap class mod 4. This is not a statement that either apex is 1.

## Exact census

Same 148,867 eligible genuine endpoints below two million as the reference computation.

- At depth 64, **98** endpoints fail the earlier retrospective cap, but only **29** actual gaps are above the prospective ceiling R_64. The other 69 were exceptions to a larger interval than was needed to classify the actual gap.
- The actual next half-gap is always classified by depth **110**, sharp in this range. The unique deepest endpoint is 1,357,201, with actual gap 132. Its R_64 is 46 half-gap units.
- If we insist on the larger original retrospective cap, all 98 exceptions disappear by depth **111**. The unique deepest endpoint is 1,357,333, with actual gap 4 but original cap 66. Its R_64 is 26, so the immediate actual gap was already classifiable at depth 64.
- The neighboring hardest endpoints therefore play different roles: one has a genuinely large next gap, while the other only fails because the original cap retains the already seen large gap. A failure of a broad interval certificate need not mean failure to classify the physical candidate.

For non-genuine prefixes even a successful shallow reset cannot generally certify height one. For example (2,3,11,13) has apex 1; appending a trial gap 0 or 2 gives apices 3 and 5 respectively. The missing primes in this example are essential to its status; it is not a consecutive-prime counterexample. A proof needs either direct control of the two representatives or a proof that the actual class avoids the bad one.

## Exact replay (JavaScript)

```js
function run(N=2000000,K=512){
 const s=new Uint8Array(N+1), ps=[];for(let p=2;p*p<=N;p++)if(!s[p])for(let j=p*p;j<=N;j+=p)s[j]=1;
 for(let p=2;p<=N;p++)if(!s[p])ps.push(p);
 const row=new Uint32Array(K+1),histo=new Map(),fails=[];
 function width(c,n){let l=0,u=c;for(let j=1;j<=n;j++){let a=row[j]/2,bot=Math.abs(l-a),top=Math.abs(u-a);l=l<=a&&a<=u?0:Math.min(bot,top);u=Math.max(bot,top);}return u-l;}
 let act64=0, actMax=0, actEndpoints=[], act111=0, prospectMiss=[], maxDepth=0,miss64=0,overPrior=0, minMargin=Infinity, predictorSum=0, remaining=0, maxAt=[];
 for(let i=0;i<ps.length-1;i++){
  let x=ps[i];for(let j=0;j<=Math.min(i,K);j++){let old=row[j];row[j]=x;x=Math.abs(x-old);}
  if(i<65)continue;
  const g=(ps[i+1]-ps[i])/2;
  let S=0,A=g,B=0;
  for(let j=1;j<=64;j++){let a=row[j]/2;S+=a;B=Math.max(B,a);A=Math.max(A,a);}
  if(g>B)overPrior++;
  let l=1,u=2*S+2;while(u-l>1){let m=(l+u)>>1;if(width(m,64)===1)l=m;else u=m;}
  predictorSum+=l;minMargin=Math.min(minMargin,l-g);
  if(g>l){act64++;if(prospectMiss.length<5)prospectMiss.push([ps[i],g,l]);}
  const rr=Math.min(K,i-1);
  let j0=0,j1=rr;
  while(j0+1<j1){const t=(j0+j1)>>1;if(width(g,t)<=1)j1=t;else j0=t;}
  if(width(g,j1)>1)act111++;
  if(j1>=actMax){if(j1>actMax)actEndpoints=[];actMax=j1;actEndpoints.push([ps[i],g,l]);}
  if(A<=l)continue;
  miss64++;
  let L=64,R=Math.min(K,i-1);if(width(A,R)!==1){fails.push([ps[i],g,A,l,width(A,R)]);remaining++;continue;}
  while(R-L>1){const m=(L+R)>>1;if(width(A,m)===1)R=m;else L=m;}
  histo.set(R,(histo.get(R)||0)+1);
  if(R>=maxDepth){if(R>maxDepth)maxAt=[];maxDepth=R;maxAt.push([ps[i],g,A,l]);}
 }
 return {n:ps.length-66,miss64,overPrior,minMargin,predictorSum,maxDepth,remaining,maxAt,act64,actMax,actEndpoints,act111,prospectMiss,fails,histo:[...histo].sort((a,b)=>a[0]-b[0])};
}
console.log(JSON.stringify(run()));
```
