# An integral parity surcharge prices every odd absolute distance

On the fixed 30-wrap ten-bit incidence board of [the three-fault result](https://github.com/eliottcassidy2000/math/blob/a42848e8debfc6f66a8dcc118d41926650d7c0b0/research/collatz-thirty-wrap-absolute-three-fault-sharp-thirty-three.md), the minimum is **43 literal cells for four wrong replies**. In the unlimited-mask-multiplicity relaxation the exact minimum at **every odd distance d≥3** is ceil((37d+5)/8). This answers the integral-bound question; it does not assert unlimited distinct products and does not concern one hidden raw table.

## Why the fractional bound loses a read

For a bank with mask rows a_j and input difference v, let W(v) be the number of rows with odd a_j dot v. Independently of masks repeated, W(v) modulo two is ((XOR of all a_j) dot v) modulo two. Take the prior weighted 18-difference certificate of total weight 37 and capacity 8 for every available mask. The following five **odd** zero-XOR relations fit its weight capacities, counting all occurrences:

```
8,64,72
32,4,36
8,512,520
383,512,895
256,960,64,128,512
```

In each relation the weight parities of its listed differences sum to zero, so at least one of its odd number of entries has even W. At odd target distance d that entry has W≥d+1. The listed occurrences are distinct slots within the 37 weighted slots; a reused numerical label draws on another unit of its capacity. Therefore 8n≥37d+5. It excludes 42 reads at distance nine and is strictly stronger than rounding the fractional bound at d congruent to 1 or 3 modulo 8. The surcharge five is best possible from parity alone: XOR mask 1015 gives exactly five even slots in this weighted certificate.

## Witness and periodic conclusion

The 43 products below are physically distinct, fit a common radius-22445 square, and give minimum distance nine across all 1,023 nonzero inputs. The established exact base banks are [15 for distance three](https://github.com/eliottcassidy2000/math/blob/2394ab2787888c2702496c396048a9c1676dd823/research/collatz-30-wrap-absolute-hybrid-code.md), [24 for five](https://github.com/eliottcassidy2000/math/blob/5f85176a8e0f5cccbaa214a51edbf21fa05f35ee/research/heraclitus_collatz_thirty_wrap_absolute_two_fault_global_optimum_20261216.md), [33 for seven](https://github.com/eliottcassidy2000/math/blob/a42848e8debfc6f66a8dcc118d41926650d7c0b0/research/collatz-thirty-wrap-absolute-three-fault-sharp-thirty-three.md), and 43 for nine here. Appending [Lagrange's 37-row distance-eight increment](https://github.com/eliottcassidy2000/math/blob/803beae380de4c90457404e17989bf9c8524383f/research/collatz-thirty-wrap-absolute-literal-distance-eight-increment.md) raises the lower bound and the construction by exactly 37 each time. This proves the claimed odd-distance formula in the mask relaxation. Appending a code without new products would be a reread; any further physical instance has to refactor the combined multiplicities into distinct cells.

```js
const M=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633], A=[1,257,3,5,9,2,18,10,530,258,386,4,36,260,8,520,72,584,16,144,80,208,48,32,96,64,128,256,768,512];
const weights=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]], rel=[[8,64,72],[32,4,36],[8,512,520],[383,512,895],[256,960,64,128,512]];
const cells=[[1,3661,4173],[3,17789,18035],[3,17651,18176],[5,19379,20497],[5,19362,20515],[5,19255,20629],[5,19116,20779],[9,20224,20396],[9,20144,20477],[2,4086,7138],[10,15927,16481],[530,17843,19615],[530,17833,19626],[386,21484,21721],[386,20929,22297],[386,20843,22389],[386,20791,22445],[36,14504,14938],[36,14337,15112],[36,14319,15131],[36,14017,15457],[260,16996,16997],[520,11912,12592],[72,17162,17480],[72,16989,17658],[584,16862,17791],[584,16159,18565],[584,16113,18618],[80,13742,13892],[208,19478,19602],[208,19334,19748],[208,19195,19891],[208,18937,20162],[48,20242,20434],[48,20167,20510],[48,20039,20641],[32,4144,4753],[32,3798,5186],[128,4643,9137],[256,4578,4854],[768,14102,14182],[768,14017,14268],[768,13751,14544]];
const p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const at=P=>M.reduce((s,z,i)=>s|((((P%z)^(P%(z+12)))&1)<<i),0);
const avail=new Set();
for(const m of M)for(let j=1;j<=30;j++)
 for(let x=j*m;x<j*(m+12)&&x<31*M[0];x++)avail.add(at(x));
if(avail.size!==A.length||A.some(a=>!avail.has(a)))throw Error("mask list");
if(weights.reduce((s,[v,w])=>s+w,0)!==37||
   A.some(a=>weights.reduce((s,[v,w])=>s+w*p(v&a),0)>8))throw Error("capacity");
const rem=new Map(weights);
for(const row of rel){
 if(!(row.length&1)||row.reduce((s,v)=>s^v,0))throw Error("dependency");
 for(const v of row){const n=rem.get(v);if(!n)throw Error("reuse");rem.set(v,n-1);}
}
if(weights.reduce((s,[v,w])=>s+w*(1-p(v&1015)),0)!==5)throw Error("parity");
const chosen=new Set();
for(const [a,x,y] of cells){
 const P=x*y;if(chosen.has(P)||P>=31*M[0]||at(P)!==a||Math.max(x,y)>22445)throw Error("cell");
 chosen.add(P);
}
const minD=Math.min(...Array.from({length:1023},(_,i)=>cells.reduce((s,[a])=>s+p((i+1)&a),0)));
if(chosen.size!==43||minD!==9)throw Error("distance");
```
