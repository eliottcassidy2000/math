# Raw lower-versus-upper order with two faults: 21–22 cells on the literal board

Keep the exact ten smaller checkpoint orders of [Euler's finite 30-wrap board](https://github.com/eliottcassidy2000/math/blob/2394ab2787888c2702496c396048a9c1676dd823/research/collatz-30-wrap-absolute-hybrid-code.md). The two possible tables at each scale are its lower order and that order plus 12. Unlike the [24-cell incidence-superposition result](https://github.com/eliottcassidy2000/math/blob/5f85176a8e0f5cccbaa214a51edbf21fa05f35ee/research/heraclitus_collatz_thirty_wrap_absolute_two_fault_global_optimum_20261216.md), there is here **one hidden table among twenty**, and the output is simply whether its order is lower or upper. Both the scale and the raw baseline can be unknown. The lower bound is **21 fixed cells** against two errors; **22 actual cells** suffice. This concerns the exact displayed board, including the residue-phase wrinkle documented in [the independent audit](https://github.com/eliottcassidy2000/math/blob/dd4ab3e63ea39166ae240a548145f38bb87ea2e6/research/collatz-petersen-integer-strip-reflection-common-aperture.md), not every infinite root progression.

## Integer certificate for the lower bound

Remove the known parity of the product from each residue parity; the corrected reply is the quotient parity. For each query let ((a_i,b_i)) denote those parities for the lower and upper rival at scale (i). Only at a wrap endpoint can either word change. Sweeping all endpoints below (31m_0) therefore includes every useful raw answer profile, even before asking for factorization; profiles differing by a common bit complement are equivalent.

Assign the table of weights below to selected pairs “lower at (i) versus upper at (j)”. The weights sum to 154, and every allowed raw query separates pairs of total weight at most 38. A two-fault decoder requires each cross pair at distance at least five, so (38nge5cdot154=770), giving (nge21). This lower bound allows repeated profiles and arbitrary integer products under the cap, and so applies to every fixed literal bank.

## A 22-cell upper bound and exact replay

Each coordinate is at most 22,297. All products are distinct and less than (31m_0), and the minimum distance over the 100 opposite-order pairs is exactly five. The decoder compares to the raw words of all twenty candidates; it never calibrates by first finding the scale.

```js
const m=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633];
const D=[[0,0,24],[8,8,14],[2,2,10],[4,4,16],[9,5,1],[9,9,10],[5,5,19],[9,1,9],[5,1,3],[3,3,14],[1,1,12],[6,6,10],[7,7,12]];
const cells=[[17789,18035],[19478,19602],[16862,17791],[20745,20888],[17843,19615],[20224,20396],[21484,21721],[17536,19008],[16159,18565],[20919,21179],[16113,18618],[14356,15092],[19334,19748],[20242,20434],[15927,16481],[14102,14182],[14337,15112],[15459,15812],[19379,20497],[14319,15131],[20929,22297],[10712,11881]];
const at=(p,i,upper)=>(Math.floor(p/(m[i]+(upper?12:0)))&1);
let endpoints=new Set([0]),profiles=new Set(),P=new Set();
for(const n of m)for(let q=1;q<=30;q++)for(const e of [0,12])
 if(q*(n+e)<31*m[0])endpoints.add(q*(n+e));
if(D.reduce((s,[i,j,w])=>s+w,0)!==154)throw Error('weight');
for(const p of endpoints){
 if(D.reduce((s,[i,j,w])=>s+w*(at(p,i,0)^at(p,j,1)),0)>38)throw Error(p);
 const b=at(p,0,0),mask=[0,1].map(e=>m.reduce((s,_,i)=>s|((at(p,i,e)^b)<<i),0));
 profiles.add(mask.join());
}
if(profiles.size!==374)throw Error('profile count');
for(const [x,y] of cells){
 if(Math.max(x,y)>22297||x*y>=31*m[0]||P.has(x*y))throw Error('cell');
 P.add(x*y);
}
let d=Infinity;
for(let i=0;i<10;i++)for(let j=0;j<10;j++)
 d=Math.min(d,[...P].reduce((s,p)=>s+(at(p,i,0)^at(p,j,1)),0));
if(P.size!==22||d!==5)throw Error('distance');
```

The exact fixed optimum remains either 21 or 22. This is separate from the known one-error feedback budgets, the pentagon-class task, and the full order-identification problem.
