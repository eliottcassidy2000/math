# Four heptagon charts are necessary and sufficient with the Fano bank after erasures

Use the seven Fano line parity reads and any distinct heptagon triangulations on the same seven labelled vertices, as in the [combined-rank theorem](https://github.com/eliottcassidy2000/math/blob/0fbda8806e3ef931a89d1d77adb3739f7dbc8933/research/first-forty-two-fano-heptagon-switching-observers.md). A chart offers the five face read positions. Count a triangle that appears in several charts only once: one physical read. We want the 15 switching coordinates even after up to one or two marked triangle erasures.

**Both tolerances need at least four charts.** There are 14 heptagon diagonals and any triangulation covers four. Three charts leave a diagonal absent. Its one Fano line is then the only read that contains this edge, since all other Fano lines are edge disjoint. Erasing that line hides a flip of the diagonal, and the flip is not a cut (a cut in K₇ cannot have size one). This is an analytic obstruction and does not depend on how many ranks were enumerated.

**Four charts and 18 distinct physical reads suffice for one erasure. Four charts and 23 distinct reads suffice for two erasures.** Those physical read counts are minimal *among four-chart banks*. To verify, take all 30 Fano systems and all four-element subsets of the 42 triangulations. Drop chart combinations whose edge union misses a diagonal. Form the distinct incidence vectors of the available triangular checks in F₂^21. Rank 15 before and after every specified erasure is exactly the desired recovery test, since all cut vectors lie in the kernel and have dimension six.

| Distinct reads | Banks surviving one erasure | Banks surviving two |
|---:|---:|---:|
| 18 | 112 | 0 |
| 19 | 378 | 0 |
| 20 | 742 | 0 |
| 21 | 1708 | 0 |
| 22 | 1988 | 0 |
| 23 | 1666 | 14 |
| 24 | 462 | 14 |
| 25 | 84 | 56 |

Vertices are 0–6 in circular order. Explicit minimal witnesses in JSON, each with line list F and chart lists C:
```json
{"one":{"size":18,"charts":[[[0,1,6],[1,2,6],[2,3,6],[3,4,6],[4,5,6]],[[0,1,6],[1,5,6],[1,2,5],[2,4,5],[2,3,4]],[[0,4,6],[0,1,4],[1,3,4],[1,2,3],[4,5,6]],[[0,5,6],[0,3,5],[0,2,3],[0,1,2],[3,4,5]]],"names":[0,10,24,36],"F":[[0,1,2],[0,3,5],[0,4,6],[1,3,4],[1,5,6],[2,3,6],[2,4,5]]},"two":{"size":23,"charts":[[[0,1,6],[1,2,6],[2,5,6],[2,3,5],[3,4,5]],[[0,3,6],[0,2,3],[0,1,2],[3,4,6],[4,5,6]],[[0,5,6],[0,1,5],[1,4,5],[1,3,4],[1,2,3]],[[0,5,6],[0,4,5],[0,2,4],[0,1,2],[2,3,4]]],"names":[3,21,32,39],"F":[[0,1,2],[0,3,4],[0,5,6],[1,3,5],[1,4,6],[2,3,6],[2,4,5]]}}
```

This extends the [polygon-only rank calculation](https://github.com/eliottcassidy2000/math/blob/0b5a43ed3658ccbd2dcccb51aaa014ef4ec88ea2/research/littlewood-tournament-switching-polygon-triangulation-rank.md) in a different direction. The [Fano/Paley period comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/484478eaddb43fd1a0fdf49ab794381df6adf7a1/abstract-concepts/paley-seven-fano-frieze-two-integral-periods.md) separates the precise missing face from bare local consistency; here a missing physical diagonal supplies the obstruction. In particular a proof of recoverability counts read positions rather than invoking 42 as a shared numeral. This does not say that the physical read minima remain optimal if one allows five or more charts, and does not reconstruct an unmarked tournament from aggregate scores.

Standalone exhaustive replay:
```js
const id=Array.from({length:7},()=>Array(7));let nb=0;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)id[i][j]=id[j][i]=1<<nb++;
const mask=([i,j,k])=>id[i][j]|id[j][k]|id[k][i];
function tri(a,b){if(b-a<=1)return [[]];let r=[];for(let k=a+1;k<b;k++)for(const x of tri(a,k))for(const y of tri(k,b))r.push([[a,k,b],...x,...y]);return r;}
function* pp(a){if(!a.length){yield [];return;}for(let i=0;i<a.length;i++)for(const q of pp(a.filter((_,j)=>i!==j)))yield[a[i],...q];}
const C=tri(0,6),tr=C.map(t=>t.map(mask)); const seen=new Set(), F=[];
for(const p of pp([1,2,3,4,5,6,7])){let a=[],L=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)if(!(p[i]^p[j]^p[k])){L.push([i,j,k]);a.push(mask([i,j,k]));}let s=a.join();if(!seen.has(s)){seen.add(s);F.push({a,L,p});}}
const t=new Int32Array(21);
function r(a,e=-1,f=-1){t.fill(0);let k=0;for(let i=0;i<a.length;i++)if(i!==e&&i!==f){let x=a[i];while(x){let j=31-Math.clz32(x);if(t[j])x^=t[j];else{t[j]=x;k++;break;}}}return k;}
const cases={}, cases2={}, constDiag=(1<<21)-1;let w=null,w2=null;
for(const f of F)for(let i=0;i<42;i++)for(let j=i+1;j<42;j++)for(let k=j+1;k<42;k++)for(let l=k+1;l<42;l++){
 const B=[...new Set([...tr[i],...tr[j],...tr[k],...tr[l]])];
 if(B.reduce((s,t)=>s|t,0)!==constDiag)continue;const A=[...new Set([...f.a,...B])];
 if(r(A)!==15||!A.every((_,e)=>r(A,e)===15))continue;
 cases[A.length]=(cases[A.length]??0)+1; let both=true; outer:for(let e=0;e<A.length;e++)for(let j=e+1;j<A.length;j++)if(r(A,e,j)<15){both=false;break outer;}if(both){cases2[A.length]=(cases2[A.length]??0)+1;if(!w2||w2.size>A.length)w2={size:A.length,charts:[C[i],C[j],C[k],C[l]],names:[i,j,k,l],F:f.L};}
 if(!w||w.size>A.length){w={size:A.length,charts:[C[i],C[j],C[k],C[l]],names:[i,j,k,l],F:f.L};}
}
console.log({cases,cases2,w,w2});
```
