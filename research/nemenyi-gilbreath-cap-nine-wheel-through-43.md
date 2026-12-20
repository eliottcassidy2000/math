# Five extra wheels lower the cap-nine odd-gap ceiling to 277

For consecutive prime gaps restricted to {2,6,10,14,18}, the [wheel through 23](https://github.com/eliottcassidy2000/math/blob/5863e434bc760194d9d4c9f19cd95671830e3277/research/nemenyi-gilbreath-odd-cap-nine-wheel-threshold-and-hot16.md) gave a ceiling of 367. Adding primes in order gives the exact wheel maxima:

| Wheel through | 23 | 29 | 31 | 37 | 41 | 43 |
|---|---:|---:|---:|---:|---:|---:|
| Maximum gaps | 367 | 323 | 299 | 287 | 283 | **277** |

An actual run above 43 satisfies all of these constraints. The exact small-start check below gives at most three gaps for starts at most 43. Thus 277 is an **unconditional** ceiling for actual runs. The wheel maximizers satisfy the listed moduli only; this is not full admissibility, actual attainment, or a proof of the Gilbreath wall. An independent [previous replay](https://github.com/eliottcassidy2000/math/blob/05b8b0d9444001f7d77716ac4e27552a4c3cdd9d/research/lagrange-gilbreath-odd-cap-nine-uniform-wheel-367.md) also diagnoses the original 367-gap witness's failure at prime 29.

No full product wheel is needed. The reduced-residue wheel through 17 cuts at every gap greater than 18. Start at such a cut and unroll just one period; no directed path crosses a cut. For each successive prime p, try each of the p omitted residue classes in the remaining block. CRT makes the class decisions independent. Deleting a class can only decrease the longest path, so if that length fails to beat the incumbents at **all** descendant levels, discard the branch. Within a block, label each position by the largest predecessor label plus one (or zero if there is no predecessor), taking predecessor offsets 2,6,10,14,18. This is the same finite nested-wheel mechanism as the [cap-seven six-phase proof](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md), but the wider alphabet needs a different initial cut.

## Exact replay

```js
{
const G=[2,6,10,14,18],P=[2,3,5,7,11,13,17],M=P.reduce((a,b)=>a*b,1),A=new Uint8Array(M).fill(1);
for(const p of P)for(let i=0;i<M;i+=p)A[i]=0;
const gates=[19,23,29,31], best=[0,0,0,0,0],wit=[], nodes=[];
function go(V,k){
 const target=k<=3?Math.min(best[3],best[4]):best[4];
 if(V.length<=target)return;
 const max=V.at(-1)-V[0], a=V[0], dp=new Int16Array(max+1).fill(-1),pre=new Int16Array(max+1), q=V.map(x=>x-a);let top=0,end=0;
 for(const i of q){
  let b=0,gap=0;for(const g of G)if(i>=g&&dp[i-g]>=b){b=1+dp[i-g];gap=g;}
  dp[i]=b;pre[i]=gap;if(b>top){top=b;end=i;}
 }
 nodes[k]=(nodes[k]??0)+1;
 if(k>=3&&top>best[k]){
  best[k]=top;const w=[];for(let i=end;pre[i];i-=pre[i])w.push(pre[i]);wit[k]=w.reverse();
 }
 if(k===4||top<=best[4])return;
 if(k<3&&top<=Math.min(best[3],best[4]))return;
 const p=gates[k];for(let r=0;r<p;r++)go(V.filter(x=>x%p!==r),k+1);
}
let cut=0,last=0;
for(let x=1;x<M;x++)if(A[x]){if(last&&x-last>18){cut=x;break;}last=x;}
if(!cut)throw Error('base cut');let V=[];
for(let x=cut;x<M+cut;x++)if(A[x%M]){if(V.length&&x-V.at(-1)>18){go(V,0);V=[];}V.push(x);}go(V,0);

if(best[3]!==323||best[4]!==299)throw Error("first lift");
}
{
const G=[2,6,10,14,18],P=[2,3,5,7,11,13,17],M=P.reduce((a,b)=>a*b,1),A=new Uint8Array(M).fill(1);
for(const p of P)for(let i=0;i<M;i+=p)A[i]=0;
const gates=[19,23,29,31,37,41,43], best=[0,0,0,323,299,0,0,0],wit=[], nodes=[];

const existing=[6,10,2,10,6,6,6,2,10,2,10,18,6,14,18,18,10,6,18,18,18,2,10,18,6,6,2,18,18,6,10,18,6,14,6,10,14,10,6,14,10,6,6,18,18,2,18,10,18,14,6,10,2,18,6,10,18,2,6,10,2,10,6,6,18,6,14,6,6,10,18,6,6,18,6,14,6,10,6,6,2,10,6,14,10,18,2,6,10,14,10,2,10,18,2,10,18,18,14,6,10,2,10,18,18,6,14,6,10,6,2,18,18,6,18,6,10,14,18,10,2,10,2,6,10,2,18,10,18,6,18,2,6,18,10,14,18,18,10,14,10,6,2,10,18,14,10,6,14,18,18,10,14,18,18,6,10,18,18,18,14,10,2,10,18,2,10,18,6,14,6,10,6,6,2,6,10,6,6,14,18,10,6,2,10,2,10,2,18,10,2,10,14,10,14,18,10,18,14,6,10,2,10,2,18,18,10,6,6,2,10,18,18,6,18,6,6,6,2,6,6,10,6,2,10,2,6,10,18,2,18,6,18,10,2,10,14,6,18,10,6,6,6,2,6,10,6,18,18,18,14,10,18,2,10,18,14,6,18,10,2,10,18,6,6,2,10,6,14,10,2,6,10,2,6,10,6,18,2,10,14,10,14,18,10,2,6,10,6,14,6,6,10,2,10,6,2,18,10];
let y=0, path=[0];for(const g of existing)path.push(y+=g);
for(let k=5;k<8;k++){const Q=gates.slice(4,k);for(let r=0;r<Q[0];r++){let a=[];for(const x of path){if(x%Q[0]===r){if(a.length>best[k]){if(Q.slice(1).every(p=>new Set(a.map(x=>x%p)).size<p))best[k]=a.length-1;}a=[];}else a.push(x);}if(a.length>best[k]&&Q.slice(1).every(p=>new Set(a.map(x=>x%p)).size<p))best[k]=a.length-1;}}
const threshold=k=>Math.min(...best.slice(Math.max(k,5)));
function go(V,k){
 const target=threshold(k);if(V.length<=target)return;
 const a=V[0], max=V.at(-1)-a,dp=new Int16Array(max+1).fill(-1),pre=new Int16Array(max+1),q=V.map(x=>x-a);let top=0,end=0;
 for(const i of q){let b=0,gap=0;for(const g of G)if(i>=g&&dp[i-g]>=b){b=1+dp[i-g];gap=g;}
  dp[i]=b;pre[i]=gap;if(b>top){top=b;end=i;}}
 nodes[k]=(nodes[k]??0)+1;
 if(k>=5&&top>best[k]){best[k]=top;const w=[];for(let i=end;pre[i];i-=pre[i])w.push(pre[i]);wit[k]=w.reverse();}
 if(k===gates.length||top<=threshold(k+1))return;
 const p=gates[k];for(let r=0;r<p;r++)go(V.filter(x=>x%p!==r),k+1);
}
let cut=0,last=0;
for(let x=1;x<M;x++)if(A[x]){if(last&&x-last>18){cut=x;break;}last=x;}
if(!cut)throw Error('cut');let V=[];
for(let x=cut;x<M+cut;x++)if(A[x%M]){if(V.length&&x-V.at(-1)>18){go(V,0);V=[];}V.push(x);}go(V,0);

if(best[5]!==287||best[6]!==283||best[7]!==277)throw Error("second lift");
for(let i=5;i<=7;i++){
 let s=0,offsets=[0];for(const g of wit[i])offsets.push(s+=g);
 if(offsets.length!==best[i]+1||[...P,...gates.slice(0,i)].some(p=>new Set(offsets.map(x=>x%p)).size===p))throw Error("witness wheel");
}
}
const allowed=new Set([2,6,10,14,18]),p=[];
for(let n=2;n<=43+278*18;n++)if(p.every(a=>a*a>n||n%a))p.push(n);
for(let i=0;p[i]<=43;i++){let j=i;while(allowed.has(p[j+1]-p[j]))j++;if(j-i>3)throw Error("small starts");}
```
