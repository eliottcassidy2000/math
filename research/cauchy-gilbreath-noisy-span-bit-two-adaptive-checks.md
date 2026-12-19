# A noisy span bit still needs only two adaptive position checks

This extends the [noisy span-bit fixed bank](https://github.com/eliottcassidy2000/math/blob/c5ffb5c51e08a9aafb1d6db9c366bf2621492c0c/research/gilbreath-frontier-one-bit-span-and-noisy-endpoint.md) and the [trusted-span adaptive bank](https://github.com/eliottcassidy2000/math/blob/a51ecf3f123ec48ef038758e15846c360747ea57/research/shannon-gilbreath-frontier-one-wrong-read-three-checks.md). Use the oriented cap-ten third row (43 entries), the wheel through 19, and the report "span is at least 292". There is at most one wrong report, including the span bit or any subsequent prefix-position check. Physical checks are not repeated. Recognize the two reference tapes as a class. The sharp budget after the third row and span bit is **two adaptive positions**, versus four fixed positions.

The base reports of both reference tapes agree. Every non-reference tape within two base discrepancies differs on exactly two base coordinates. This follows from the two-disagreement inverse census: there are exactly seven rivals on the 19-wheel, whose row discrepancy sets are shown below. Therefore if a base transcript can be explained by both a reference and a rival, each explanation has already spent the error. Further reports in such a branch are exact. Otherwise accept or reject immediately according to the only surviving class.

| Sole deviation in the received base transcript | Required exact position offsets (named by the first reference) |
|---|---|
| Third-row address 8 reports 1 | 60 |
| Address 12 reports 1 | 60 and one of 88, 96, 100 |
| Address 16 reports 1 | one of 88, 96, 100 |
| Address 41 reports 1 | 282 |
| Address 42 reports 1 | 282 and 292 |
| Span bit reports below 292 | 292 |

Reject if any queried prefix position differs from **both reference values** (at all queried addresses the two reference values coincide). For the two-read branches, a mismatch suffices immediately. In particular, reporting 1 at address 42 can be explained either by moving the site at 282 with the full span or by shortening the endpoint. These two simplest rivals differ from the first reference at disjoint singleton positions, so **no single position check** works on this transcript. Address 12 has a separate disjoint-support lower bound.

Without the outside span bit, feedback cannot help even if the entire third row and every prefix position can be read in any order: one 288 alias and one reference differ in only two reports over that whole bank. A full transcript one error away from each gives identical answers to every possible adaptive query. This is report-level robustness, not robustness to one physical endpoint error corrupting both the span bit and the endpoint report. It is also a finite wheel-admissible inverse census, not a statement about consecutive primes.

Archive transfers: the [first finite named read bank](https://github.com/eliottcassidy2000/abstract-structures/blob/6b4d3587e4342d356ea4fb7dc749e7d4a0579a0c/concepts/local-update-global-read/gilbreath-frontier-sixteen-row-three-pins.md) distinguishes noiseless recognition from correction; the [tournament lift incidence audit](https://github.com/eliottcassidy2000/math/blob/3ab225f2b051f55b41ed389088c20fb6ae5b6cd7/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md) motivates retaining labels instead of just image sizes; and the [Petersen quotient](https://github.com/eliottcassidy2000/math/blob/3c963603ea88d55fe1d050d4d6d9bf2b37430b5d/05-knowledge/results/five_seven_twelve_seventeen_moore_splitting_20261203/README.md) highlights the distinction between a realized fiber and a quotient ambiguity.

## Reproducible check

```js
function inverse(){
 const H=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292].map(x=>x/2);
 const d=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));const W=d(d(d(H.slice(1).map((x,i)=>x-H[i]))));
 const table=[];for(let a=0;a<625;a++){let q=a,v=[];for(let i=0;i<4;i++){v.unshift(1+q%5);q=Math.floor(q/5);}table[a]=d(d(d(v)))[0];}
 const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47],found=[],z=[0];let nodes=0;
 function dfs(k,l,s,m3,m5,m7,bad){
  nodes++;if(k===46){let fail=P.slice(3).find(p=>new Set(z.map(x=>x%p)).size===p)??Infinity;found.push({s,bad:[...bad],fail:fail===Infinity?99:fail,z:[...z]});return;}
  for(let a=0;a<5;a++){
   const n=s+a+1,r3=m3|1<<(n%3),r5=m5|1<<(n%5),r7=m7|1<<(n%7);
   if(r3===7||r5===31||r7===127)continue;
   const j=l*5+a,err=k>=3&&table[j]!==W[k-3];if(err&&bad.length===2)continue;
   z.push(n);if(err)bad.push(k-3);
   dfs(k+1,j%125,n,r3,r5,r7,bad);
   if(err)bad.pop();z.pop();
  }
 }
 dfs(0,0,0,1,1,1,[]);return {nodes,found};
}

const {found}=inverse(), F=found.filter(t=>t.fail>19);
const d=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
for(const v of F){
 v.row=d(d(d(v.z.slice(1).map((x,i)=>x-v.z[i])))).concat(Number(v.s>=146));
 v.target=!v.bad.length;
}
const T=F.filter(v=>v.target), H=T[0], distance=(a,b)=>a.filter((x,i)=>x!==b[i]).length;
if(F.length!==9||T.length!==2||distance(T[0].row,T[1].row)!==0||
   F.some(v=>!v.target&&distance(v.row,H.row)!==2))throw Error("base");
const banks={8:[60],12:[60,88],16:[88],41:[282],42:[282,292],43:[292]};
const seen=[];
for(let j=0;j<44;j++)for(let x=0;x<=(j===43?1:4);x++){
 if(x===H.row[j])continue;
 const R=H.row.slice();R[j]=x;
 const C=F.filter(v=>distance(v.row,R)<=1&&!v.target);
 if(!C.length)continue;
 const idx=banks[j].map(p=>H.z.indexOf(p/2));
 if(T.some(t=>idx.some(k=>t.z[k]!==H.z[k]))||
    C.some(v=>idx.every(k=>v.z[k]===H.z[k])))throw Error("bank");
 if((j===12||j===42)&&H.z.some((_,k)=>C.every(v=>v.z[k]!==H.z[k])))throw Error("lower bound");
 seen.push([j,x]);
}
if(JSON.stringify(seen)!=="[[8,1],[12,1],[16,1],[41,1],[42,1],[43,0]]")throw Error("branches");
const alias=F.find(v=>v.s===144&&distance(v.z,H.z)===1);
if(!alias||distance(alias.row.slice(0,43),H.row.slice(0,43))!==1)throw Error("no-bit lower bound");
```
