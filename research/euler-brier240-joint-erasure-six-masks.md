# Six joint-erasure masks among the 24 minimal Brier repairs

On the fixed base of [the sharp 19-prime period-240 family](./brier240-fixed-template-global-nineteen-guard-optimum.md), let J be the exponents which still have a guard on **both** signs after any one of the retained primes is erased. Equivalently each sign has two distinct prime hits at every phase in J. Apply this to all [24 classified five-prime repairs](./euler-brier240-minimal-repair-factorization.md), always dropping the redundant old guard 61681.

The 24 placements give exactly six joint masks, each occurring four times. Every mask contains the same **20-phase core**. Their union has **32** phases. Omitting the order-80 prime gives 24 jointly protected phases, while retaining it gives 26, irrespective of which order-240 prime is kept. Minus marginal protection stays 76; plus marginal protection is 120 without order 80 and 122 with it.

## Exact factorization

The two possible minus packing geometries add, respectively,
```
{7,103,151,199}    or    {31,79,127,223}.
```
The plus packing adds independently one of
```
empty,    {38,118},    {158,238}.
```
The empty case omits order 80. The two pairs result from assigning it to opposite children of the original plus hole. Swapping the names of the two order-48 guards and swapping the names of same-role plus repair guards leave the corresponding incidence mask unchanged. The sets in those two registers are pairwise disjoint and disjoint from the fixed core:
```
15,25,35,51,55,75,85,95,111,115,135,145,155,171,175,195,205,215,231,235
```

## Standalone finite replay

```js
const old=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const D=[16,48,48,80,240,240];
let out=new Map, marginal=new Map;
for(const [dyadic,A,B] of [[7,15,47],[15,23,39]])for(const [u,v] of [[A,B],[B,A]])
for(let i=3;i<6;i++)for(let j=i+1;j<6;j++)for(const [p,q] of [[78,198],[198,78]]){
 const R=old.concat([[0,16,dyadic, (dyadic+8)%16],
 [0,48,u,(u+24)%48],[0,48,v,(v+24)%48],
 ...[[i,p],[j,q]].map(([k,e])=>[0,D[k],(e+D[k]/2)%D[k],e%D[k]])]);
 const J=[],N=[0,0];
 for(let x=0;x<240;x++){const t=N.map((_,s)=>R.filter(row=>x%row[1]===row[2+s]).length);
 if(t.some(y=>!y))throw Error("uncovered");
 if(t.every(y=>y>=2))J.push(x);for(let s=0;s<2;s++)N[s]+=+(t[s]>=2);}
 const key=J.join(",");out.set(key,1+(out.get(key)??0));
 const k=[...N,J.length].join(",");marginal.set(k,1+(marginal.get(k)??0));
}
const masks=[...out.keys()].map(s=>s.split(",").map(Number));
const core=masks[0].filter(x=>masks.every(m=>m.includes(x)));
if(out.size!==6||[...out.values()].some(x=>x!==4)||new Set(masks.flat()).size!==32||
   core.join()!=="15,25,35,51,55,75,85,95,111,115,135,145,155,171,175,195,205,215,231,235"||marginal.get("76,120,24")!==8||
   marginal.get("76,122,26")!==16)throw Error("census");
```

This gives a robustness criterion to choose among already minimal covers. It is not a robustness optimum over every period-240 template.
