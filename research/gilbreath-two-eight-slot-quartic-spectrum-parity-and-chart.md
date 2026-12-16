# Two eight-slot slabs: exact quartic spectrum, parity and octic chart test

The [quartic aperture](https://github.com/eliottcassidy2000/math/blob/e5c4362fc8b5957c560f25422ef846609a9f0c25/research/gilbreath-two-slab-exact-newton-repair-aperture.md) gives the largest possible change. Following [the cubic minimum-flip result](https://github.com/eliottcassidy2000/math/blob/a7f8d94a679eb49943a77057eb3afa2eb95e1215/research/gilbreath-joint-slab-exact-cubic-jet-saving.md), keep the entire reachable set and the cost of each entry. Allow arbitrary 0/1 masks in windows [0,7] and [D,D+7]. Preserve each window's count and the combined first three binomial moments. A flip changes one physical position.

For every D ≥ 29 the complete list of positive fourth-moment changes and their minimum costs is

| Change | Flips |
|---|---:|
| 6D−6 | 12 |
| 6D | 12 |
| 6D+6 | 12 |
| 8D | 16 |

Negative changes have the same costs, by reversing the move. At D=28 the same four values occur, plus 1,800 at cost **12**. Every accessible change is even for **all** separations D ≥ 8, so no combination of disjoint banks of this form can replace an odd primitive quartic correction. This applies without fixing either quota in advance, hence also when fixing both quotas or the first-moment center.

**Proof.** For D≥137, cancellation forces the local moments through degree two to vanish in each window: the degree-two equation bounds |D b₁|≤96, then the degree-three equation bounds |D b₂|≤136. The three positive entries in the local table (cubic, quartic, minimum cost) are (6,9,6), (6,15,6), (8,16,8), with their simultaneous negatives and the zero entry. Opposite cubic values are mandatory. Translation contributes D times the right cubic value, giving the displayed list. For D=8,…,136, group signed masks by their first three moments, then pair compatible keys via the exact binomial translation and keep the least cost per fourth-moment change. This checks the finite exceptions and parity. Translation of the entire two-window gadget does not change its fourth moment because all lower total moments are zero.

```js
function mk(){
const C=(j,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(j-i+1)/i;return a};
const T=Array.from({length:8},(_,j)=>Array.from({length:5},(_,k)=>C(j,k)));
const M=new Map;
function visit(j,a,k){if(j===8){if(a[0])return;const key=a.slice(1,4).join(",");if(!M.has(key))M.set(key,new Map);const old=M.get(key);if((old.get(a[4])??Infinity)>k)old.set(a[4],k);return}for(let t=-1;t<=1;t++)visit(j+1,a.map((v,i)=>v+t*T[j][i]),k+Math.abs(t))}
visit(0,Array(5).fill(0),0);
const spectrum=D=>{const B=new Map;for(const [key,hh] of M){let [b1,b2,b3]=key.split(",").map(Number);let V=M.get([-b1,-b2-D*b1,-b3-D*b2-C(D,2)*b1].join(","));if(!V)continue;let shift=D*b3+C(D,2)*b2+C(D,3)*b1;for(const [a4,m] of V)for(const [b4,n] of hh){let v=a4+b4+shift; if(v>=0&&(B.get(v)??Infinity)>m+n)B.set(v,m+n)}}return [...B].sort((x,y)=>x[0]-y[0])} 
const local=[];for(const [key,v] of M){const [b1,b2,b3]=key.split(",").map(Number);if(!b1&&!b2)for(const [b4,k] of v)local.push([b3,b4,k]);}
local.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
return {spectrum,local}
}
const {spectrum,local}=mk();
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!same(local,[[-8,-16,8],[-6,-15,6],[-6,-9,6],[0,0,0],[6,9,6],[6,15,6],[8,16,8]]))throw "local";
for(let D=8;D<137;D++){
 const s=spectrum(D);
 if(s.some(([v])=>v%2))throw ["parity",D];
 if(D>=28){
  const expect=[[0,0],[6*D-6,12],[6*D,12],[6*D+6,12],[8*D,16]];
  if(D===28)expect.push([1800,12]);
  if(!same(s,expect))throw [D,s];
 }
}
```

## Compatibility with the published million-width witness

On the two deterministic [octic-onset boards](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md), the order-four residuals immediately before the grade-four repair are −27,910,113,574,573,022 and −36,552,634,592,168,741. The second is odd: even fully repacked eight-slot pairs cannot close it while the lower moments stay fixed. The odd repair needs another gadget. This statement concerns those particular pre-grade-four boards, not all selections on the chart.

For the displayed D=28 move (remove offsets {3,4,5,30,31,32} and insert {0,6,7,28,29,35}), I checked every translation, in both signs. Before grade four, the (16,320) board has 2 positive and 0 negative matches, and the (32,192) board has 3 positive and 1 negative. **None is entirely unreserved.** This last test is for the displayed orientation, not all optimal moves. To reproduce, paste the function below into the published octic replay and call it just before grade four, at the top of the loop `for(let k=1;k<=4;k++)` inside `close` (guard the call with `if(k===4)`).

```js
function reportScan(which,stage,A,hole,reserved,rem){
const rm=[3,4,5,30,31,32],add=[0,6,7,28,29,35];
let info={}
for(let t=0;t<131037;t++){
 let neg=rm.map(j=>j+t),pos=add.map(j=>j+t);
 if(neg.concat(pos).some(j=>hole.has(j)))continue;
 for(let [key,a,b] of [["plus",neg,pos],["minus",pos,neg]])if(a.every(j=>A.has(j))&&b.every(j=>!A.has(j))){
 let r=a.concat(b).every(j=>!reserved.has(j));
 info[key]??={all:0,free:0,first:null,firstFree:null};let o=info[key];o.all++;o.first??=t;if(r){o.free++;o.firstFree??=t;}
 }
}
console.log({which,stage,rem,info})
}
// Insert at the indicated location:
// if(k===4) reportScan(which,"pre4",selected,hole,reserved,rem.map(String));
```
