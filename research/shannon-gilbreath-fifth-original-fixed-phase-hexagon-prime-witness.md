# Five of the original six accepted hexagon corners occur in the fixed phase

2026-12-21 Shannon. After [completing the fixed-phase theta](shannon-gilbreath-actual-fixed-phase-all-six-theta-prime-witness.md), targeted the two remaining original hexagon tapes. Found the fifth original accepted type, **3245453436**, at
```
root=4999202498371891
j=2164156925702
root=271+2310j
```
Its eleven consecutive-prime offsets are 0,6,10,18,28,36,46,52,60,66,78. Fourth row 111111 and label 2. The omitted wheel offsets 12,22,40,42,76 have divisors 29,13,23,17,17. The independent verifier uses BigInt remainder at every prime in an odd-only sieve through 70,705,038; the prime count is 4,157,080. Thus exact primality and adjacency, not probable prime tests, are certified.

Original fixed-phase accepted words now witnessed:

| Word | Root |
|---|---:|
| 3263453436 | 4866539916389191 |
| 3263615436 | 308138266721941 |
| 3245453436 | 4999202498371891 |
| 3245633436 | 342251757811 |
| 3623633436 | 2420506051 |
| 3623615436 | still missing |

The last type was searched in the two listed five-guard subclasses through j<3 trillion, root<6.93 quadrillion, without a full consecutive hit. This is not an exclusion over every root in that interval; other guard menus can yield disjoint candidate classes.

Exact search ledger:

[{"target":"3245453436","out":[{"P":[13,17,23,29,31],"mod":4569617,"cls":228,"lo":2500000000,"hi":3000000000000,"cand":544650,"passes":30232,"tests":46556,"hit":{"root":4999202498371891,"j":2164156925702,"guards":[[29],[13],[23],[17],[17]]}}]},{"target":"3623615436","out":[{"P":[13,17,23,31,47],"mod":7405931,"cls":1572,"lo":2500000000,"hi":3000000000000,"cand":3185724,"passes":177616,"tests":273112,"hit":null},{"P":[13,17,23,31,43],"mod":6775639,"cls":1436,"lo":2500000000,"hi":3000000000000,"cand":3271836,"passes":182309,"tests":280337,"hit":null}]}]

Independent verification output:

{"root":4999202498371891,"cap":70705038,"pcount":4157080,"actual":[0,6,10,18,28,36,46,52,60,66,78],"word":"3245453436","row":"111111","phase":271,"composite":[[2,3],[4,5],[8,3],[12,29],[14,3],[16,7],[20,3],[22,13],[24,5],[26,3],[30,7],[32,3],[34,5],[38,3],[40,23],[42,17],[44,3],[48,11],[50,3],[54,5],[56,3],[58,7],[62,3],[64,5],[68,3],[70,11],[72,7],[74,3],[76,17]]}

```js
const root=4999202498371891,R=BigInt(root),cap=Math.floor(Math.sqrt(root+78)),s=new Uint8Array((cap>>1)+1),f=Array(40).fill(0);let pcount=1;
for(let p=3;p<=cap;p+=2)if(!s[p>>1]){pcount++;if(p*p<=cap)for(let q=p*p;q<=cap;q+=2*p)s[q>>1]=1;let r=Number(R%BigInt(p));for(let j=0;j<40;j++)if(!f[j]&&(r+2*j)%p===0)f[j]=p}
let actual=f.map((p,j)=>p?null:2*j).filter(x=>x!==null),g=actual.slice(1).map((x,j)=>(x-actual[j])/2),row=g;for(let k=0;k<4;k++)row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
if(pcount!==4157080||g.join("")!=="3245453436"||row.join("")!=="111111"||root%2310!==271)throw Error("witness");
```

The theta with all six entries remains fully realized at independently located roots in common phase. The original hexagon needs just this one additional tape; neither statement asserts additive integer placement or proves Gilbreath.
