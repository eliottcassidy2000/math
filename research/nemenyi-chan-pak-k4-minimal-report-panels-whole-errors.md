# Exact K4 low-bit prices for whole-report errors

In the [original 193-mask strong-border bank](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md), use Lagrange's [wider tournament readout](https://github.com/eliottcassidy2000/math/blob/023f6435ba35fa45cd0da89f26666ead6116cbb4/research/lagrange-chan-pak-k4-three-erasure-safe-reports-fifteen-low-bits.md): from a single strong host count W, transmit a chosen number of low bits of (W−1)/2. The fault may replace or erase the **entire numerical report**, not separate individual bits. Minimize fixed physical reports first, then total transmitted low bits within that report count.

| Example fault allowance | Minimum fixed reports | Minimum total bits at that count | Example (mask, width) assignments |
|---|---:|---:|---|
| One wrong report or two announced erasures | 4 | 21 | (3208,5), (642,5), (562,5), (83,6) |
| One wrong and one erased, or three erased | 5 | 28 | (3208,5), (562,5), (138,5), (1217,6), (3097,7) |
| Two wrong reports, or four erased | 6 | 35 | (3080,5), (3208,6), (920,6), (409,6), (83,6), (114,6) |

The first row needs six bits if all reports have equal width. Allowing more reports than the minimum is a different optimization and is not ruled out as a way to save bits.

## Exact criterion

For e wrong reports and s announced erasures, every pair of cores needs report-distance at least d=2e+s+1. Since **no single exact report identifies all 64 cores**, d reports are impossible: a pair colliding in any selected report has distance at most d−1. At d+1 reports the condition is exactly that **every pair of reports is jointly injective**. This turns the mixed-width problem into a weighted clique on report/precision pairs. Only the low widths 1,…,10 matter since all exact nonnegative encoded values are at most 997; widths above 10 add nothing. Vertices from the same physical mask are never adjacent.

For each pair of masks, a core pair with v₂ difference α in the first and β in the second requires s>α or t>β for widths s,t; identical counts have valuation infinity. Intersect these requirements across all 2,016 core pairs. The replay uses suffix maxima to compute the resulting compatibility thresholds, then finds the minimum-cost cliques by ordered intersection of neighboring address sets. At weights 21, 28 and 35 it finds respectively **12, 6 and 3** minimum-width panels. The exact lower bounds do not assume uniform precision or use an unrestricted alphabet model.

## Replay

Use the host-count table generator from the [cited Lagrange note](https://github.com/eliottcassidy2000/math/blob/023f6435ba35fa45cd0da89f26666ead6116cbb4/research/lagrange-chan-pak-k4-three-erasure-safe-reports-fifteen-low-bits.md) through the construction of its `tab` and `masks` arrays. That table holds the raw strong count W; the code below converts it to (W−1)/2. The chosen banks can be independently verified just by deleting all but each pair of reports and checking 64 distinct answer pairs.

```js
const X={masks,tab:tab.map(v=>Array.from(v,w=>(w-1)>>1))};
if(X.masks.length!==193||Math.max(...X.tab.flat())!==997||
 X.tab.some(v=>new Set(v).size===64))throw Error("bank");
const solve=({masks,tab})=>{
const n=tab.length,W=10,H=Array.from({length:W},()=>Array.from({length:W},()=>Array(n).fill(0n))),I=new Map(Array.from({length:n},(_,i)=>[1n<<BigInt(i),i]));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 let sep=Array(W+1).fill(1), bad=0;for(let u=0;u<64;u++)for(let v=0;v<u;v++){
 const a=tab[i][u]^tab[i][v],b=tab[j][u]^tab[j][v];if(!(a|b)){bad=1;break;}
 const d=a?31-Math.clz32(a&-a):W,e=b?32-Math.clz32(b&-b):W+1;sep[d]=Math.max(sep[d],e);
 }if(bad)continue;
 for(let s=W-1;s>=0;s--){sep[s]=Math.max(sep[s],sep[s+1]);for(let t=sep[s+1]-1;t<W;t++){H[s][t][i]|=1n<<BigInt(j);H[t][s][j]|=1n<<BigInt(i);}}
}

const ALL=(1n<<BigInt(n))-1n;
function minimum(k,cap){let best=cap+1,tot=0,out=null;
 function walk(P,C,left,minS,paid){
  if(!left){if(paid<best){best=paid;tot=0;out=P;}tot++;return;}
  if(paid+left*(minS+1)>best)return;
  for(let s=minS;s<W;s++){
   if(paid+left*(s+1)>best)break;
   let set=C[s];
   if(P.length&&P.at(-1)[1]===s)set&=~((1n<<BigInt(P.at(-1)[0]+1))-1n);
   for(let D=set;D;D&=D-1n){const i=I.get(D&-D),B=C.map((m,t)=>t<s?0n:m&H[s][t][i]);
    walk([...P,[i,s]],B,left-1,s,paid+s+1);
   }
  }
 }
 walk([],Array(W).fill(ALL),k,0,0);
 return {k,best,tot,out:out?.map(([i,s])=>[masks[i],s+1])};}
return [minimum(4,24),minimum(5,32),minimum(6,40)];
};
const got=solve(X);
if(got.map(z=>z.best+":"+z.tot).join()!=="21:12,28:6,35:3")throw Error("optimum");
for(const z of got)for(let i=0;i<z.k;i++)for(let j=0;j<i;j++){
 const [p,s]=z.out[i],[q,t]=z.out[j],a=X.tab[masks.indexOf(p)],b=X.tab[masks.indexOf(q)];
 if(new Set(a.map((v,h)=>(v&((1<<s)-1))+":"+(b[h]&((1<<t)-1)))).size!==64)
  throw Error("pair injection");
}
```

This concerns precision after computing a physical tournament count, not the bit communication required to produce it or a rank perturbation of the Tate type.
