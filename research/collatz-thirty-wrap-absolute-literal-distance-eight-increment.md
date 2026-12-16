# A literal 37-cell distance-eight increment on the 30-wrap board

On the ten-scale board of the [24-cell two-error result](https://github.com/eliottcassidy2000/math/blob/5f85176a8e0f5cccbaa214a51edbf21fa05f35ee/research/heraclitus_collatz_thirty_wrap_absolute_two_fault_global_optimum_20261216.md) and the [33-cell three-error result](https://github.com/eliottcassidy2000/math/blob/a42848e8debfc6f66a8dcc118d41926650d7c0b0/research/collatz-thirty-wrap-absolute-three-fault-sharp-thirty-three.md), a smaller exact distance increment is 37 reads for distance eight, rather than 74 for sixteen. The **entire increment can be realized with distinct products on the same fixed board**. To use it with a base bank, refactor the combined support multiset from scratch; do not count an old product twice.

| Target distance | Reads, exactly | Common square radius for these witnesses |
|---|---:|---:|
| 8 | 37 | 22445 |
| 13 (six errors) | 61 | 23249 |
| 15 (seven errors) | 70 | 23417 |

The earlier weighted certificate charges at most eight per read and requires total charge at least 37 times the target distance. Its rounded lower bounds for distances 8, 13, 15 are exactly 37, 61, 70. The 37-row bank jointly certifies that 37/8 is the **exact fractional optimum** (scale its multiplicities by 1/8). It also improves the abstract repeatable step to eight distance units. That iteration allows unbounded mask multiplicities only; this note certifies the indicated physical concatenations, not arbitrarily many fresh products on a single board.

The readout is the parity-incidence code on arbitrary ten-bit inputs, not the parity of one orbit or the raw comparison among twenty tables. The upper bounds are square radii of these constructions, not radius optimality across all designs. Every selected product is less than 31 times the minimum order even when not every cell in the square is.

```js
const M=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633];
const plus8=[[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]];
const base5=[1,5,9,10,530,386,36,260,72,584,144,48,96,128,768,1,3,386,36,260,520,584,208,48];
const base7=[1,257,3,5,5,5,9,2,10,530,386,386,386,36,36,36,260,8,520,72,584,584,584,144,208,208,48,48,48,96,128,768,768];
const weights=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]];
const parity=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
const mask=P=>M.reduce((s,n,i)=>s|((((P%n)^(P%(n+12)))&1)<<i),0);
const slots=new Map();
for(const n of M)for(let j=1;j<=30;j++)for(let p=j*n;p<j*(n+12)&&p<31*M[0];p++){
 const a=mask(p);
 if(!slots.has(a))slots.set(a,new Set());
 slots.get(a).add(p);
}
if(slots.size!==30||weights.reduce((s,[a,w])=>s+w,0)!==37||
 [...slots.keys()].some(a=>weights.reduce((s,[v,w])=>s+w*parity(a&v),0)>8))
 throw Error("dual");
const step=plus8.flatMap(([a,n])=>Array(n).fill(a));
function certify(T,D,R){
 const products=new Set(),Q=[];
 for(const a of new Set(T)){
  let need=T.filter(b=>b===a).length;
  for(const p of slots.get(a)){
   for(let x=Math.ceil(p/R);x*x<=p;x++)if(p%x===0){
    if(products.has(p))throw Error("reused product");
    products.add(p);Q.push([x,p/x,a]);need--;break;
   }
   if(!need)break;
  }
  if(need)throw Error("not enough factored products");
 }
 const d=Math.min(...Array.from({length:1023},(_,i)=>T.reduce((s,a)=>s+parity(a&(i+1)),0)));
 if(d!==D||Q.length!==Math.ceil(37*D/8))throw Error("distance");
 return Q;
}
certify(step,8,22445);
certify(base5.concat(step),13,23249);
certify(base7.concat(step),15,23417);
```
