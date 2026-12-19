# Rule 126: exact optimal column pairing and failure of convex order

[Euclid's column collision series](https://github.com/eliottcassidy2000/abstract-structures/blob/202df4e33b299b09a0366dbba3d7e60f83f6e04f/abstract-concepts/rule126-cross-reset-column-collision-series.md) shows that within-panel columns have greater collision mass than cross-reset columns at large widths. This is not convex-order dominance. At width 32 the excess of the within-panel hinge sum over the crossing hinge sum is −3 for φ(x)=(x−14)_+ and +13 for φ(x)=(x−27)_+. These use the public single-seed Rule 126 orbit only.

There is also a precise transport target if the columns may be renamed first. Write C and B for the two column count lists, with equal total T. For any permutation matching columns, at most min(C_i,B_j) triples in source column i can stay in its matched target column j, and that maximum is simultaneously attainable by filling all those matches then distributing the residual triples. The best permutation sorts both lists in the same order. In fact when a≤a' and b≤b', uncrossing gives |a−b|+|a'−b'|≤|a−b'|+|a'−b|. Thus the exact least number of triples forced to leave their chosen matched column is
```
M = (1/2) sum_i |C_sorted(i) − B_sorted(i)|.
```
This achieves the optimum as a transport of individual triples (not necessarily a local geometric bijection). It is different from [the fixed-column midpoint lower bound](https://github.com/eliottcassidy2000/math/blob/c8daeac042a744bf8156f392a4d438abd61ed6e0/research/rule126-crossing-panel-midpoint-cut-exact-surplus.md), which does not allow renaming, or [Cauchy's reversible tiling map](https://github.com/eliottcassidy2000/math/blob/a840e9a6bacf6eba5899a592128e11808d8aabca/research/cauchy-rule126-reversible-colored-strip-bijection.md), which retains names without optimizing how far they move.

At width 32 the optimum still moves 19 of 495 triples. At widths 2^10, 2^14 and 2^17 it moves exactly 3,607 of 283,667; 395,755 of 45,642,179; and 15,183,113 of 2,061,980,415, respectively. Through widths 2^5 to 2^17 neither vector majorizes the other: the sorted top-prefix sums have both signs. This table is finite. In particular it does not establish that the moved proportion tends to zero.

## Reproducible count

This uses the same binary carry condition as Euclid's reader, but sends each prefix to its actual column instead of taking a tensor square. All counters are exact integers in float64 for the stated widths: the total path count at each width is bounded by 4^17 < 2^53 before the terminal pruning. The smaller width hinge data can also be verified by the direct three-mask count in Euclid's note.
```js
function bank(cross,K) {
  const E=[], S=[], ids=new Map;
  function id(s) {
    const k=s?.join(",")??"_";
    if(!ids.has(k)){ids.set(k,S.length); S.push(s);}
    return ids.get(k);
  }
  id(null);
  for(let i=0;i<S.length;i++){
    const s=S[i],row=[[],[]]; E.push(row);
    const [xp,up,ep,yp,C,D]=s??[0,0,0,0,0,0];
    for(let x=0;x<2;x++)for(let u=0;u<2;u++)for(let e=0;e<2;e++){
      const z=up-e+D, y=z&1, G=xp^x;
      if(s&&(up&&G!==(1^u)||ep&&G!==(1^e)||yp&&G!==(1^y)))continue;
      row[x].push(id([x,u,e,y,cross?(C+x+e)>>1:0,(z-y)/2]));
    }
  }
  const f=S.map(s=>{
    if(!s)return 1;
    const [xp,up,ep,yp,C,D]=s,y=up+D,G=xp^1;
    if(!cross)return Number(y===0&&(!(up||ep||yp)||xp===1));
    return Number(!(C||y<0||up&&G!==0||ep&&G!==1||yp&&G!==(1^y)));
  });
  const V=Array.from({length:K+1},()=>new Float64Array(S.length));
  const A=Array.from({length:K+1},(_,k)=>new Float64Array(2**k)); V[0][0]=1;
  function walk(k,s){
    const v=V[k]; A[k][s]=f.reduce((t,c,i)=>t+c*v[i],0);
    if(k===K)return;
    const w=V[k+1];
    for(let b=0;b<2;b++){
      w.fill(0);
      for(let i=0;i<v.length;i++)if(v[i])for(const j of E[i][b])w[j]+=v[i];
      walk(k+1,s+b*2**k);
    }
  }
  walk(0,0);return A;
}
const C=bank(true,17),B=bank(false,17);
for(let k=0;k<C.length;k++){
  const a=C[k].sort(),b=B[k].sort(),n=a.length;
  let pre=0,lo=0,hi=0,m=0,t=0;
  for(let i=n-1;i>=0;i--){
    pre+=b[i]-a[i]; lo=Math.min(lo,pre); hi=Math.max(hi,pre);
    m+=Math.abs(a[i]-b[i]); t+=a[i];
  }
  if(pre||k>=5&&!(lo<0&&hi>0))throw Error([k,pre,lo,hi]);
  const hinge=h=>b.reduce((s,v)=>s+Math.max(0,v-h),0)-a.reduce((s,v)=>s+Math.max(0,v-h),0);
  if(k===5&&(hinge(14)!==-3||hinge(27)!==13))throw Error("hinges");
  console.log(k,m/2,t);
}
```
