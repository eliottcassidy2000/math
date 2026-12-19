# Extended onset census: an exact finite four-row pattern in elapsed slack

Extend the [all-budget skeleton bound and 102 certified onsets](https://github.com/eliottcassidy2000/math/blob/7a107fe8cd1b7618391458fa1a32ba900fa8c759/research/rule30-near-extremal-all-budget-skeleton-lengths-and-onset-tables.md) by reusing one exact-cost transfer for all budgets.

* Gap-share budgets **0–86** all have onset 40+6 floor(B/2).
* Elapsed-share budgets **0–110** have onset 42 floor(r/4)+table[r mod 4][b], where B=7r+b and the four rows are
```
44, 45, 45, 46, 50, 51, 51
52, 56, 57, 57, 58, 62, 63
63, 64, 68, 69, 69, 70, 74
75, 75, 76, 80, 81, 81, 82.
```

This is an exact bounded census of **198 budgets**, not an all-budget extrapolation of either onset formula. For elapsed share it exposes a four-row pattern: adding 28 slack moves the onset by 42 wherever both budgets have been checked, or shifts the numerator degree by 58. The skeleton bound alone instead permits a shift of 56 in the capped path length plus the added denominator allowance; it does not account for the signed cancellations.

## Reproducible exact-cost batch

Use the published width-21 graph constructor. For time m propagate the counts by **exact** cumulative slack up to the largest budget. Taking cumulative sums over that coordinate produces all budget counts simultaneously. For r=floor(B/q), the numerator degree bound H(B)+4(r+1) is already proved; differencing through the bound therefore certifies the actual degree. The top-coefficient argument gives earliest onset D−4(r+1)+1 exactly.

~~~js
const E=fullGapGraph(21);
const table=[[44,45,45,46,50,51,51],[52,56,57,57,58,62,63],
             [63,64,68,69,69,70,74],[75,75,76,80,81,81,82]];
for(const [W,q,maxB] of [[[-1,-1,3,-1],2,86],[[-2,-3,9,-5],7,110]]){
 const V=E.length,P=new Int32Array(V);
 for(let k=0;k<V;k++){
  let hit=false;E.forEach((R,i)=>R.forEach((j,g)=>{if(j>=0&&P[j]<P[i]+W[g]){
   P[j]=P[i]+W[g];hit=true;}}));
  if(!hit)break;if(k===V-1)throw Error("positive cycle");
 }
 const G=E.map((R,i)=>R.flatMap((j,g)=>j<0?[]:[[j,P[j]-P[i]-W[g]]]));
 const stride=maxB+1,lim=(q===2?44:50)+18*Math.floor(maxB/q)+10;
 let F=new Map([[0,1n]]), S=Array.from({length:maxB+1},()=>[]);
 for(let m=0;m<=lim;m++){
  let A=Array(stride).fill(0n);
  for(const [k,a] of F)A[k%stride]+=a;
  let t=0n;for(let b=0;b<=maxB;b++){t+=A[b];S[b].push(t);}
  const N=new Map();
  for(const [k,a] of F){
   const v=Math.floor(k/stride),b=k%stride;
   for(const [u,s] of G[v])if(s+b<=maxB){const key=u*stride+s+b;N.set(key,(N.get(key)??0n)+a);}
  }
  F=N;
 }
 for(let B=0;B<=maxB;B++){
  const r=Math.floor(B/q),b=B%q,s=S[B];
  for(let k=0;k<=r;k++)for(let i=s.length-1;i>=4;i--)s[i]-=s[i-4];
  const d=s.findLastIndex(x=>x!==0n),onset=d-4*(r+1)+1;
  const want=q===2?40+6*r:42*Math.floor(r/4)+table[r%4][b];
  if(onset!==want)throw Error(JSON.stringify({B,q,onset,want}));
 }
}
~~~

The pattern is a diagnostic for a future proof of numerator cancellations, not evidence about the actual singleton's center without a separate link to the exterior.