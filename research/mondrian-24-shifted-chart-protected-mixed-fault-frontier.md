# Authentication repairs the shifted-chart mixed-fault impossibility

Keep the [shifted Mondrian chart and unknown amplitude model](https://github.com/eliottcassidy2000/math/commit/2f2c740d7d90faa837d89c199e57ecc3b534d69d). Authorize a fixed set of authenticated labels (neither overwritten nor erased); unprotected queries can suffer one wrong report plus one flagged erasure. Either query mode can be protected: width-change bit or exact width. Each label is read once. Lexicographically minimizing total reads and then exact reads, the sharp fixed frontier, for zero through three protected labels, is:
```
protected labels        0           1       2       3
(total, exact)      impossible     (8,5)   (6,1)   (3,1)
```
In particular two authenticated reads suffice with just one exact width across the whole six-query bank.

- One protected: protected change-bit at 4; ordinary exact reads at 5,6,9,11,13 and ordinary change-bits at 2,3.
- Two protected: protected change-bit at 4 and exact width at 7; ordinary change-bits at 2,3,5,6.
- Three protected: protected change-bits at 2,4 and exact width at 7.

For necessity and sufficiency every pair of states must differ on a protected report, or differ on at least four ordinary reports. The latter threshold is exact: erase one disagreement and distribute the remaining at most two disagreements across the two potential errors. Only equality patterns of nonzero shift magnitudes matter to pair disagreements: they are either equal or unequal, and their signed tile coefficients lie in {−1,0,1} with magnitude positive. Thus three test magnitudes already suffice for this fixed-bank census (two would also suffice). There is no statement about an adaptive protected mode.

```js
const U=[[2,0,0,0,1],[3,0,0,0,-1],[4,0,0,1,0],[5,0,0,-1,-1],
 [6,0,1,0,0],[7,0,-1,-1,-1],[8,1,0,0,0],[9,-1,-1,-1,-1],
 [11,-1,-1,-1,-1],[13,-1,-1,-1,-1]];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const W=[[0,0]],D=[];for(let i=1;i<=4;i++)for(let k=1;k<=3;k++)W.push([i,k]);
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++){
 let [c,a]=W[i],[d,b]=W[j],B=0,E=0;
 U.forEach((r,k)=>{if(Boolean(r[c+1])!==Boolean(r[d+1]))B|=1<<k;
 if(r[c+1]*a!==r[d+1]*b)E|=1<<k});D.push([B,E]);
}
const ans=Array(4).fill(null);
for(let A=0;A<1024;A++){let k=pc(A);if(k>3)continue;
 for(let X=A;;X=(X-1)&A){let R=1023^A;
  for(let B=R;;B=(B-1)&R){
   for(let Y=B;;Y=(Y-1)&B){let n=k+pc(B),q=pc(X|Y);
    if((!ans[k]||n<ans[k][0]||n===ans[k][0]&&q<ans[k][1])&&
      D.every(([b,e])=>(b&A|e&X)!==0||pc(b&B|e&Y)>=4))ans[k]=[n,q];
    if(!Y)break;
   }if(!B)break;
  }if(!X)break;
 }
}
if(JSON.stringify(ans)!=='[null,[8,5],[6,1],[3,1]]')throw Error(ans);
```
The spare authenticated coordinate matters because it protects a distinction, not because it adds numerical precision. This is distinct from [authenticating geometric cuts within one nearby chart](https://github.com/eliottcassidy2000/math/commit/db6f960239af6b3c71ef2b012a12d71644161bce).
