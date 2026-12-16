# One fewer independent baseline bit in the 304-wrap Collatz Petersen square

In the [paired-cell LCM construction](https://github.com/eliottcassidy2000/math/blob/a8e4b400c4284cd3a87c3b4e60d12d5e1e195d68/research/collatz-petersen-lcm-balanced-square-304-305.md), keep the square side factors (299,302) and (300,303), and the same shift interval 0≤d≤11 and residues h=1 and h=−1. The minimum baseline rank modulo known constants is **8 on the 304-wrap rail and 9 on the 305-wrap rail**. Both original boards have rank 9. The plus assignment can thus use eight shared independent noiseless calibration cells for all fifteen main cells, for a total of 23 rather than 24 under this linear method. A single error in a shared read can propagate; this rank statement is not a fault-tolerant calibration guarantee.

Expansion of the census: try all ten-element subsets of [297,308] or [298,309], not just permutations of the original boards. Each side has exactly one feasible coefficient set with LCM edge products, no third divisor and its given rectangular factor budget. Fix its minimum coefficient at vertex 0 by Petersen vertex transitivity. On the plus side 12 assignments have rank 8 and 36 rank 9. All 12 minus assignments have rank 9.

For an edge with endpoint LCM L, lower-branch baseline at coefficient a is floor(L/a) mod 2, after removing known product parity. This formula is exact eventually because the nonintegral limiting quotients are separated from wrap boundaries and the smaller table is on the upper side at each integral endpoint. The paired calibration products have this same baseline regardless of branch. Normalizing each row at coefficient 0 removes the irrelevant constant. Rank gives the number of independent values needed to synthesize all rows by XOR, and choosing a row basis supplies actual calibration cells. The bound is for this LCM/shift/side-budget ansatz, not all calibrated Petersen banks at the same wraps.

```js
const E=[];for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]);
const G=Array.from({length:10},(_,i)=>E.filter(e=>e.includes(i)).map(e=>e.find(j=>j!==i)));
const gcd=(a,b)=>b?gcd(b,a%b):a;
function rank(rows){const v=Array(10).fill(0);let r=0;for(let x of rows){if(x&1)x^=1023;while(x){const j=31-Math.clz32(x);if(v[j])x^=v[j];else{v[j]=x;r++;break;}}}return r;}
const rows=(A,F)=>F.map(([x,y])=>A.reduce((s,a,i)=>s|((Math.floor(x*y/a)&1)<<i),0));
for(const [lo,X,Y,target,expected,A0,F0] of [[297,299,302,8,{"8":12,"9":36},[297,301,299,298,302,303,308,300,306,304],[[297,301],[101,297],[101,300],[299,301],[44,301],[187,252],[298,299],[299,300],[76,300],[149,302],[153,298],[153,202],[297,302],[152,302],[88,266]]],[298,300,303,9,{"9":12},[298,303,299,301,308,304,309,302,300,306],[[298,303],[152,298],[152,302],[299,303],[103,303],[103,300],[299,301],[299,302],[153,302],[44,301],[300,301],[76,300],[154,298],[187,252],[153,206]]]]){
 const A=Array.from({length:12},(_,i)=>lo+i),hist={};let sets=0;
 for(let i=0;i<12;i++)for(let j=i+1;j<12;j++){
  const B=A.filter((_,k)=>k!==i&&k!==j),ok=Array.from({length:10},()=>[]),deg=Array(10).fill(0);
  for(let u=0;u<10;u++)for(let v=0;v<u;v++){
   const z=B[u]*B[v]/gcd(B[u],B[v]);
   if(B.some((w,k)=>k!==u&&k!==v&&z%w===0))continue;
   for(let x=Math.ceil(z/Y);x<=X;x++)if(z%x===0){ok[u][v]=ok[v][u]=[x,z/x];deg[u]++;deg[v]++;break;}
  }
  if(deg.some(v=>v<3))continue;
  const a=Array(10).fill(-1);a[0]=0;let ct=0;
  function visit(k,used){
   if(k===10){
    ct++; const F=E.map(([u,v])=>ok[a[u]][a[v]]),D=a.map(i=>B[i]);
    const r=rank(rows(D,F));hist[r]=(hist[r]??0)+1;return;
   }
   for(let v=1;v<10;v++)if(!(used>>v&1)&&G[k].every(w=>a[w]<0||ok[v][a[w]])){
    a[k]=v;visit(k+1,used|1<<v);a[k]=-1;
   }
  }
  visit(1,1);if(ct)sets++;
 }
 if(sets!==1||JSON.stringify(hist)!==JSON.stringify(expected)||rank(rows(A0,F0))!==target)
   throw Error('census');
 const r=lo===297?297:1227,h=lo===297?1:1535;
 const U=153600n*BigInt(Y)+1n,V=153600n*BigInt(X)+BigInt(h),M=U*V;
 const a=A0.map(d=>BigInt(d)*M-BigInt(((h*d-r)%1536+1536)%1536));
 const R=BigInt(X)*U>BigInt(Y)*(V+1n)?BigInt(X)*U:BigInt(Y)*(V+1n);
 if(R*R>=BigInt(lo===297?305:306)*a.reduce((x,y)=>x<y?x:y))throw Error('wrap cap');
 const seen=new Set;
 for(let i=0;i<15;i++){
  const [x,y]=F0[i],L=BigInt(x*y),P=L*M,Q=L*(U-1n)*(V+1n);
  if(x>X||y>Y||P>=Q||seen.has(P)||seen.has(Q))throw Error('factor or cell');
  seen.add(P);seen.add(Q);
  for(let j=0;j<10;j++){
   const n=a[j],e=E[i].includes(j);
   if(n%1536n!==BigInt(r)||P/n-P/(n+12n)!==BigInt(e)||Q/n!==P/n||
      Q/(n+12n)!==P/n||Number(Q/n%2n)!==(rows(A0,F0)[i]>>j&1))
    throw Error('physical calibration');
  }
 }
 console.log({r,hist});
}
```
