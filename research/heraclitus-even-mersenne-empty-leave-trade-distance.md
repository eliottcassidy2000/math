# Even Mersenne clocks: costs of trades that leave every pair covered

This extends the [even-clock balanced-window characterization](https://github.com/eliottcassidy2000/abstract-structures/blob/e1e0d3c782f635cb9869b9c137a01cb7654b7cbe/concepts/local-update-global-read/even-mersenne-perfect-packings-balanced-windows.md) in the direction of the [odd-clock swap trades](https://github.com/eliottcassidy2000/math/blob/7bbba9d415ad11af52d10bfa9a0620d60f96d236/research/tournament-mersenne-adjacent-swap-exact-repair-distance.md). Here both packings have exactly the same empty leave. Let m≥4 be even, N=2^m−1, and use the named unit doubling clock. Cost counts removed progressions (equally, added progressions), not their combined symmetric difference.

## Exact window cost

Use the [endpoint-chart recurrence](https://github.com/eliottcassidy2000/math/blob/943903ca8541cafc2fcfad46ebd7623aa7b8702f/research/cauchy-odd-mersenne-every-rainbow-leave-cyclic-interval-proof.md)
`G_(i−1) = 1 − (I+T^(2^i))G_i`
with indices cyclic, where T shifts the read address forward one. Start at layer m−1 with binary words f,g of two full packings. Let u=f−g. After k steps backward, subtraction gives up to sign
`W_k u(s) = Σ_{j=0}^{2^k−1} u(s+j·2^(m−k))`, for k=0,…,m−1.
Indeed the last k binary factors give every subset sum of the k powers, or all stated multiples of the lowest power once. The k=0 case is just u. All layers have exactly N/3 selected progressions (solve the count recurrence s_(i−1)+2s_i=N around the even cycle). Thus each layer's replacements are half its L¹ difference and the exact total is
`cost(f,g) = (1/2) Σ_k ||W_k(f−g)||₁`.

If f,g replace just one marked-layer progression whose addresses differ by h, the k-th term is
`min(2^k, dist_N(2^k h))`, where `dist_N(x)=min(x mod N, −x mod N)`.
A point is read by an interval of exactly 2^k window starts in the stride chart. Their starting addresses differ, in that chart, by the inverse stride times h, namely 2^k h. The symmetric difference of two equal cyclic intervals of length L is twice the minimum of L, N−L, and their cyclic displacement. Here L≤(N+1)/2 and the distance term is at most (N−1)/2, so the N−L entry can be omitted. This is conditional on both words actually giving packings, not a rule to make an arbitrary single replacement legal.

## A universal short-trade barrier

No layer can agree for two distinct packings: the recurrence backward would then make all layers agree. If each layer changes at least twice, the total cost is at least 2m. Otherwise reindex by the one-replacement layer and rescale sites by a unit so it is layer m−1. This conjugates the physical charts, so the same single-displacement formula applies. For even m≥8 suppose cost <2m. In the last m/2 terms, 2^k≥2^(m/2)≥2m, so all their distances d_k=dist_N(2^k h) must be strictly below 2m. Since 2m<N/4, doubling gives d_(k+1)=2d_k throughout this final run. The run contributes at least 2^(m/2)−1 because its first nonzero distance is at least one; the earlier terms contribute at least m/2. This is already ≥2m. Therefore **no trade costs less than 2m on any even Mersenne clock m≥8**. No claim is made that the bound is sharp for all these clocks.

There is also an addressed obstruction at the simplest full packs. In the endpoint chart the three periodic words select one residue class modulo 3. A one-replacement departure from such a word is impossible at every even m≥4. Normalize the removed address to 0. The length-two test in stride 2^(m−1) says selected sites cannot be neighbors in that stride. A new point in either other residue class has exactly one stride-neighbor in class 0, which must have been the removed site, so the only candidates are ±2^(m−1). In the length-four stride-2^(m−2) chart these candidates move index 0 to ±2. The window [−2,1] loses its only selected point for a move to +2, and reflection handles −2 by the window [−1,2]. Both violate its lower bound one. Thus the periodic words have no single-replacement neighbor *in any layer*, although other full packs can have them.

## At fifteen sites

The balanced-window criterion exhausts 48 words of weight five. Among their 1,128 unordered pairs the costs and multiplicities are
`8:180, 10:120, 12:90, 14:180, 16:480, 18:60, 20:18`.
In particular the exact minimum is 8. For example endpoint words {0,1,2,3,4} and {0,1,2,3,6} have the profile (1,2,4,1), while {0,1,2,3,4} and {0,1,2,11,14} have the profile (2,2,2,2). Both trades cost eight, but they distribute the repair differently. This separates the even empty-leave changes from the three-for-three odd trades that alter the leave.

```js
const N=15,m=4,cols=[];
const mod=x=>(x%N+N)%N;
const val=(f,k,s)=>{let y=0;for(let j=0;j<2**k;j++)y+=f[mod(s+j*2**(m-k))];return y;};
function words(v){
 if(v.length<5){for(let i=(v.at(-1)??-1)+1;i<N;i++)words([...v,i]);return;}
 const f=Array.from({length:N},(_,i)=>+v.includes(i));
 for(let k=1;k<m;k++)for(let s=0;s<N;s++){
   const y=val(f,k,s);if(y<Math.floor(2**k/3)||y>Math.ceil(2**k/3))return;
 }
 cols.push({v,f});
}
words([]);
const hist={};
for(let i=0;i<cols.length;i++)for(let j=i+1;j<cols.length;j++){
 const u=cols[i].f.map((x,s)=>x-cols[j].f[s]);
 let cost=0;for(let k=0;k<m;k++)for(let s=0;s<N;s++)cost+=Math.abs(val(u,k,s))/2;
 hist[cost]=(hist[cost]??0)+1;
}
if(cols.length!==48||JSON.stringify(hist)!=='{"8":180,"10":120,"12":90,"14":180,"16":480,"18":60,"20":18}')throw Error("census");
```

## The exact minimum at 63 sites is fourteen

For m=6 the minimum of the single-replacement cost formula over all 62 nonzero h is 14. If there is no one-replacement layer, a trade costing less than 14 must have profile (2,2,2,2,2,2) or (2,2,2,2,2,3) in some cyclic rotation. Choose the first layer so that a possible 3 appears last, and dilate by a power of two to put the first layer at m−1. Translate one positive site to 0. The signed difference at the first layer is then two +1 sites and two −1 sites, the first positive at 0. The replay exhausts all 113,460 such patterns under the signed recurrence; none has either profile. This excludes 12 and 13 even without testing whether the signed patterns come from actual binary packings.

For sharpness take the interval of 21 chosen sites ending at 0, and move its endpoint 0 to 8 (the [movable-endpoint digit family](https://github.com/eliottcassidy2000/math/blob/86468fbd4b6412726a03765598db22bb8db2e37a/research/cauchy-even-mersenne-full-packings-dyadic-window-criterion.md)). Both pass every actual balanced-window test, with profile (1,2,4,1,2,4); hence fourteen replacements suffice.

```js
{
const m=6,N=63,M=x=>(x%N+N)%N;
let min=Infinity;
for(let h=1;h<N;h++){
 let z=0;for(let k=0;k<m;k++){const d=M(2**k*h);z+=Math.min(2**k,d,N-d);}
 min=Math.min(min,z);
}
function next(v,h){const B=new Map();for(const [i,c] of v){
 B.set(i,(B.get(i)??0)-c);const j=M(i-h);B.set(j,(B.get(j)??0)-c);
}return [...B].filter(([,c])=>c);}
let n=0;
for(let a=1;a<N;a++)for(let b=1;b<N;b++)if(a!==b)
for(let c=b+1;c<N;c++)if(a!==c){
 n++;let v=[[0,1],[a,1],[b,-1],[c,-1]],good=true;
 for(let j=m-1;j>0;j--){
   v=next(v,2**j);
   if(v.some(([,x])=>Math.abs(x)>1)||(j!==1?v.length!==4:![4,6].includes(v.length))){good=false;break;}
 }
 if(good)throw Error("short signed trade");
}
if(n!==113460||min!==14)throw Error("bad census");
const f=new Set([0,62,61,60,59,58,57,56,55,54,53,52,51,50,49,48,47,46,45,44,43]),g=new Set([8,62,61,60,59,58,57,56,55,54,53,52,51,50,49,48,47,46,45,44,43]),profile=[];
for(let k=0;k<m;k++){
 const L=2**k,lo=Math.floor(L/3),hi=Math.ceil(L/3);let d=0;
 for(let s=0;s<N;s++){
   let a=0,b=0;for(let j=0;j<L;j++){const t=M(s+j*2**(m-k));a+=+f.has(t);b+=+g.has(t);}
   if(a<lo||a>hi||b<lo||b>hi)throw Error("not a full packing");
   d+=Math.abs(a-b)/2;
 }
 profile.push(d);
}
if(profile.join()!=="1,2,4,1,2,4")throw Error("bad witness");
}
```
