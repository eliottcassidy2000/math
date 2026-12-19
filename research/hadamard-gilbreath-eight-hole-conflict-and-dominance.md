# Two exact extensions of five-block roughness

## Eight-hole obstruction on five unchanged A tapes
Starts 0,64,100,50,54 mod 103 leave residues 8,20,38,48,55,79,87,101 uncovered by the 235 A marks. One named hole fills each. For every other relevant prime align all five tapes at zero: the union reduces to the same A marks plus the five local holes 58,82,150,162,190. That 52-offset list is admissible, checked through 52. Above 243 even the entire expanded board cannot saturate a wheel. The replay below lifts the shifts by CRT and verifies every one-hole deletion. Mixed tapes have reached ten holes; this certificate uses only A and common alignment away from 103.

```js
const A=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const P=Array.from({length:242},(_,i)=>i+2).filter(p=>{
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;
});
const M=P.filter(p=>p!==103).reduce((v,p)=>v*BigInt(p),1n);
const S=[0,64,100,50,54].map((r,i)=>{
 let k=0n;while(M*k%103n!==BigInt(r))k++;
 return M*(k+103n*BigInt(i));
});
const marks=S.flatMap(s=>A.map(x=>s+BigInt(x)));
const H=[[2,150],[2,162],[5,190],[2,190],[3,58],[3,82],[1,190],[5,150]].map(([i,h])=>S[i-1]+BigInt(h));
const bad=T=>P.filter(p=>new Set(T.map(x=>x%BigInt(p))).size===p);
if(bad([...marks,...H]).join()!=='103'||
 H.some((_,i)=>bad([...marks,...H.filter((_,j)=>i!==j)]).length))
 throw Error('eight-hole certificate');
```

## Coefficientwise dominance over the original 82 boards
The four dimension-21 boards maximize the number of admissible named subsets at every size 2 through 21, not just maximum size. They have 2,621,440 subsets each. The two cap-239 runners-up have 1,835,008 each. All six tie at 22 singletons.

With 22 individually possible holes, the winners have a two-edge star and the runners-up a four-cycle, all other holes free. Their polynomials are (1+t)^19(1+3t+t²) and (1+t)^18(1+4t+2t²); the difference is (1+t)^18(2t²+t³). Every other board has at most 21 individually possible holes; each winner contains a full 21-site simplex plus extra faces at every size 1 through 20. At size 21 no other board qualifies.

[Exact 82-board replay](https://github.com/eliottcassidy2000/math/blob/93f21e9f16ab4c26c1d97f19f2f7fd4c6e290d81/research/hadamard-gilbreath-five-roughness-dominance.js). The two methods, inclusion-exclusion over forbidden sets and over intersections of maximal faces, agree coefficient by coefficient across all 82. These are admissibility results, not actual prime occurrences or weighted CRT densities.
