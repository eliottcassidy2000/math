# The first gap can stay exactly 1 in a full-rank interior lift

[Hadamard's full wall rank](https://github.com/eliottcassidy2000/math/blob/e38e34eaf2f3a4ac2940c44a8131916693dc969d/research/gilbreath_full_wall_horizon_rank_and_pascal_delay_20261214.md) gives N−2 independent sign bits for the supplied prime chart mod 4 and supplies unanchored integer completions. Here is an exact first-gap-1 version. It holds the whole **interior** low chart fixed rather than the original prime wall low chart. The new wall low chart is also fixed across completions but need not be the prime one.

## Statement and proof

Take the N positive even interior gaps of a prime prefix, with first half-gap parities 1,1,0, and prescribe their residues mod 8. Hold their complete interior absolute-difference chart mod 4 fixed. Then there exist positive integer tapes beginning with exactly 1 and with the prescribed interior residues, for which:

- all comparisons are strict;
- the induced interior chart mod 4 is identical to the prime interior chart;
- the induced wall chart mod 4 is fixed across the entire family;
- every assignment of the mod-8 top bits at wall depths 3 through N occurs, with the earlier mod-8 wall depths fixed.

First choose any signs on interior gates at half-modulus outputs, holding other signs to a reference. Compute the signed table mod 8 forwards. Flipping a sign at output 2 mod 4 changes the mod-8 value by 4 and leaves the mod-4 chart unchanged. Then integrate backwards from a positive apex in the correct residue class. For each row its signed differences are the already constructed positive deeper row; choose the row's left constant in the right residue class and raise it by a whole-row multiple of 8 until all entries are positive. This gives a strict interior tape U. This part is the [integer chart inverse](https://github.com/eliottcassidy2000/math/blob/1d1a61d642e92dcad9b6e314a914597966b99151/research/weil_gilbreath_tensor_transport_exact_census_realized_integer_charts_20261214.md).

Now add the same sufficiently large multiple T of 8 to **only** the top interior row and prepend the exact gap 1. Translation of that row disappears after one difference, so every deeper interior row is untouched. If V_t is its leading interior value at depth t≥1, it suffices to choose T so that U_0+T−1>Σ V_t. Then the first wall shift is positive, and all later comparisons against the interior are negative: the wall at time n≥1 is
```
W_n = U_0+T−1 − Σ_(1≤t<n) V_t .
```
Modulo 4 these values are independent of all chosen flips and lifts. The wall lower chart may change relative to the prime chart; for the prime prefix 2,3,5,7,11 the new wall at depth 3 is 3 mod 4, not 1.

Each active interior sign moves the wall top bits by its Pascal column: signs in the rest of the chart are immaterial to this *binary linear difference* when reducing the contribution of 4 modulo 8. The first-influence pivot argument uses only interior cells. On diagonal n=t+i+1 there is an active gate iff the first n interior half-gap parities are not all equal, by stripping off the binary first differences from right to left, or by the full-horizon rank proof above. Thus there is a triangular pivot at every n=3,...,N and no pivot before 3. This proves the exact 2^(N−2) profile count. In the example with eight prime interior gaps (2,2,4,2,4,2,4,6) all 64 profiles were recovered in the direct replay.

The consequence is specific: exact first gap plus all prime-derived **interior** mod-4 data and initial mod-8 data do not determine later wall high bits. The construction does not preserve the exact next gap, bounded initial gap heights, primality of cumulative sums, or the prime wall's mod-4 residues. Those are legitimate extra constraints, not consequences of this rank theorem.

## Three archive routes

[Marked metric refinement](https://github.com/eliottcassidy2000/abstract-structures/commit/47b82646e06583fdade52efcc13030679fa1f9cf) suggests holding the nominated anchor even when augmenting auxiliary measurements; [mixed polar welding](https://github.com/eliottcassidy2000/abstract-structures/commit/45b2fe5adb9698fffdcb02eb2aa1bf83f0492f54) suggests keeping two incomparable anchors separately (the actual first gap and the complete interior residue chart); [span fiber exchangeability](https://github.com/eliottcassidy2000/abstract-structures/commit/a2a010e8579f5d54a0908384576697d368ba428d) suggests proving nonidentification inside a measured fiber, not inferring actual prime variation.

```js
const mod=(x,m)=>((x%m)+m)%m;
function rows(u){
 let A=[u];while(u.length>1){u=u.slice(1).map((v,i)=>Math.abs(v-u[i]));A.push(u);}return A;
}
let st=392716;function bit(){st=(Math.imul(st,1664525)+1013904223)|0;return(st>>>29)&1;}
function replay(u){const n=u.length, base=rows(u), marks=[],res=[u.map(x=>x%8)];
 for(let t=0;t<n-1;t++){
  marks[t]=base[t+1].map((v,i)=>{let q=Math.sign(base[t][i+1]-base[t][i])||1;if(v%4===2&&bit())q=-q;return q;});
  res.push(marks[t].map((q,i)=>mod(q*(res[t][i+1]-res[t][i]),8)));
 }
 let U=[res.at(-1)[0]||8];for(let t=n-2;t>=0;t--){
  let y=[res[t][0]];for(let i=0;i<U.length;i++)y.push(y[i]+marks[t][i]*U[i]);
  let k=8*Math.max(0,Math.ceil((1-Math.min(...y))/8));U=y.map(x=>x+k);
 }
 let V=rows(U);
 let T=8*(1+Math.ceil(V.slice(1).reduce((a,y)=>a+y[0],0)/8));
 let full=rows([1,...U.map(x=>x+T)]);
 for(let a=1;a<=n;a++){
  if(full[a][0]!==U[0]+T-1-V.slice(1,a).reduce((z,y)=>z+y[0],0))throw Error('wall');
  if(a<n&&full[a].slice(1).some((x,i)=>x%4!==base[a][i]%4))throw Error('chart');
 }if(full[0][0]!==1||full[0].slice(1).some((x,i)=>x%8!==u[i]%8))throw Error('anchor');
 return full.map(y=>y[0]%8);
}
let count=new Set();for(let k=0;k<2000;k++)count.add(replay([2,2,4,2,4,2,4,6]).join());if(count.size!==64)throw Error('profile count');
```
