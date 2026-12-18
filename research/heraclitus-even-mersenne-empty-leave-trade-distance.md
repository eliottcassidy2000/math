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
