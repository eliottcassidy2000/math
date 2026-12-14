# Exact wheel-margin charges stabilize within one wheel turn

Start from the [threshold lift for crossing locks](https://github.com/eliottcassidy2000/math/blob/12ad8b521aa335e99dcf877d963a5486ee43fa7a/research/gilbreath_unknown_wheel_phases_threshold_lift_overlapping_spans_20261214.md), the [exact-margin charge test](https://github.com/eliottcassidy2000/math/blob/8431b9656cc319639663f5781788d5a931c3b223/research/gilbreath_unknown_phase_exact_margin_threshold_charges_20261214.md), and [Weil's two-sided band test](https://github.com/eliottcassidy2000/math/blob/78f5907d20ff37d9e152a887dd6401f775a91d0b/research/weil_gilbreath_crossing_wheel_signed_band_component_gap_20261214.md). The change with radius is itself constrained. Fix the common missed residues and assume a feasible wheel radius exists; let k0 be the first. The tight classes of the lifted network become **exactly the classes of its radius-independent graph at every k≥k0+W**. This is sharp. It places every temporary change in the score's congruence/charge test inside the first W radii.

## Why a whole turn suffices

The static graph retains the wheel relations, positivity, anchor, and locked span bounds but removes the two edit-radius edges per driver (and hence their threshold versions). Within a fixed low phase a, increasing k by W keeps all endpoints of the threshold edges unchanged and raises every radius-dependent edge weight by exactly one. Every directed cycle at a feasible k has nonnegative weight. Thus at k+W every cycle that uses a radius edge has strictly positive weight. The surviving zero cycles are exactly the static ones, regardless of a. If k≥k0+W then k−W is feasible by monotonicity. Tight-edge strongly connected components at any feasible potential are exactly the classes connected by zero cycles; every zero cycle forces all of its edges tight, and all tight cycles have weight zero. Consequently static and full components coincide, with the same forced potential offsets.

Moreover the component partition can only split with increasing k, even when the edge endpoints change across low phases. The lifted integer feasible vectors are nested with k, the threshold network is integral, and a pair is in one tight class precisely when its difference is constant on the feasible set. The last fact follows either by comparing shortest paths both ways or by the tight-cycle description. If a class stays intact, the offset stays the same because every earlier feasible vector remains feasible. So there are at most V−1 strict splits, where V is the number of threshold vertices, as well as at most W possible early change radii.

Sharp even at W=3: take reference labels (5,17,19,29), lock both ends and lock the span from 17 to 19. Omit residue zero mod 3. The middle two perturbations must agree at some z=t. Their opposite nonzero reference residues force t≡0 mod3. At radii 0,1,2 we must have t=0, while at radius 3 both ±3 become feasible. Those two interior threshold rows lose their absolute tie to the anchor at exactly k0+W. This is a wheel example, not a claim that the displayed labels are consecutive primes.

## Consequence for one exact margin or band

Let the weight of a free class be the sum of the objective coefficients inside that class. If the nonzero weights in the **static** graph all have absolute value g, every feasible radius in the tail k≥k0+W has the full g-step score rail between its network extrema, with the **same residue mod g** throughout. That residue is compulsory even at smaller radii: both the static class offsets and anchor apply there too.

For any exact target on this rail, compute the two one-sided inverse radii with that same missed class. Their maximum is the first bracketing radius b. The exact first hit in the tail is max(b,k0+W), if both one-sided thresholds are feasible. In particular if b≥k0+W the two one-sided tests already give the exact global first hit. In the transient prefix one can recover every constant-component interval without scanning W trial radii. Given the partition at its left endpoint and at the end, binary search for the first split (partition equality is monotone), and repeat. With at most V−1 splits, this uses O(V log(2W)) SCC/feasibility calls. On any interval passing the equal-charge test, find the first bracketed target on its fixed rail directly; do not confuse uncertified intervals with infeasible ones.

The same partition search can use the wider-band certificate: if the class-charge gcd is g and maximum magnitude is J, round the target band to the compulsory g-rail. If it contains at least J/g consecutive rail sites, bracketing by the two extrema suffices on that partition. Genuinely narrower bands and nonuniform charges can still have holes. For example on the (313,317,331,337,347) crossing-lock example, the only legal free offset is t=0 or 3 even at unrestricted radius (positivity gives −1≤t≤4 and the shared omission forces t=0 mod 3). The exact plus-change set remains {0,6}, not an interval in units of 3. Stabilization does not make arbitrary exact targets polynomial.

## Replay

Static and radius-dependent graphs were built separately. Across 434 feasible random charts with wheels 3,5,15 and optional crossing locks, all 1,736 stabilized partitions **and relative offsets** matched statics. The sharp fixture above differs from the static partition at exactly radii 0,1,2 in the first six checked radii. The proof is independent of prime realizability or genuine fold signs.

```js
const md=(a,m)=>(a%m+m)%m;
function graph(d,locks,W,miss,k){
 const N=(d.length+1)*W+1, O=N-1, es=[];
 function put(u,v,c){es.push([u,v,c]);}
 const at=(i,r)=>W*i+r;
 function abs(i,j,c){for(let r=0;r<W;r++)put(at(i,md(r-c,W)),at(j,r),-Math.floor((r-c)/W));}
 let h=0;
 for(let j=0;j<=d.length;j++){
  if(j){abs(j-1,j,k);abs(j,j-1,k);abs(j,j-1,d[j-1]-1);h+=2*d[j-1];}
  for(let r=0;r<W;r++){
   let u=at(j,r), v=at(j,(r+1)%W), wrap=+(r===W-1);
   put(u,v,wrap);
   if(miss.some(([p,a])=>md(h+2*r,p)===a))put(v,u,-wrap);
  }
 }
 for(let [i,j,b] of locks){abs(i,j,b);abs(j,i,-b);}
 for(let r=0;r<W;r++){put(O,r,-+(r>0));put(r,O,+(r>0));}
 return {N,es};
}
function feasible({N,es}){
 const a=Array(N).fill(0);
 for(let k=0;k<N;k++){
  let d=false;
  for(let [u,v,c] of es)if(a[u]+c<a[v]){a[v]=a[u]+c;d=true;}
  if(!d)return true;
 }
 return false;
}
const G=graph,Fe=feasible;
function make(d,locks,W,miss,k,onlyStatic){
 let v=G(d,locks,W,miss,k);if(!onlyStatic)return v;const N=v.N, O=N-1, es=[];
 function E(u,v,c){es.push([u,v,c]);}let m=(a,b)=>(a%b+b)%b;const A=(i,r)=>W*i+r;
 const B=(i,j,c)=>{for(let r=0;r<W;r++)E(A(i,m(r-c,W)),A(j,r),-Math.floor((r-c)/W));};
 let h=0;for(let i=0;i<=d.length;i++){
  if(i){B(i,i-1,d[i-1]-1);h+=2*d[i-1];}
  for(let r=0;r<W;r++){let o=+(r+1===W),u=A(i,r),v=A(i,(r+1)%W);E(u,v,o);if(miss.some(([p,a])=>m(h+2*r,p)===a))E(v,u,-o);}
 }
 for(let [i,j,b] of locks){B(i,j,b);B(j,i,-b);}
 for(let r=0;r<W;r++){E(O,r,-+(r>0));E(r,O,+(r>0));}
 return {N,es};
}
function part({N,es}){
 let p=Array(N).fill(0);
 for(let i=0;i<N;i++){let hit=false;for(let [u,v,w] of es)if(p[v]>p[u]+w){hit=true;p[v]=p[u]+w;}if(!hit)break; if(i===N-1)throw Error("infeasible");}
 let R=Array.from({length:N},(_,i)=>{let a=new Uint8Array(N);a[i]=1;return a;});
 for(let [u,v,w] of es)if(p[v]===p[u]+w)R[u][v]=1;
 for(let z=0;z<N;z++)for(let i=0;i<N;i++)if(R[i][z])for(let j=0;j<N;j++)R[i][j]|=R[z][j];
 return Array.from({length:N},(_,i)=>{let j=0;while(!R[i][j]||!R[j][i])j++;return [j,p[i]-p[j]];});
}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
let seed=1001;const R=x=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>9)%x);
let hit=0,cnt=0;
for(let t=0;t<720;t++){
 const n=2+R(5),d=Array.from({length:n},()=>1+R(9)),W=[3,5,15][R(3)],locks=[[0,n,0]],miss=W%3===0?[[3,1+R(2)]]:[];
 if(W%5===0)miss.push([5,1+R(4)]);
 if(n>=3){let a=1+R(n-1),b=1+R(n-1);if(a!==b)locks.push([a,b,R(5)-2]);}
 let k=0;while(k<12&&!Fe(make(d,locks,W,miss,k,false)))k++;if(k===12)continue;hit++;
 let staticP=part(make(d,locks,W,miss,0,true));
 for(let l of [k+W,k+W+1,k+2*W-1,k+2*W+3]){if(!eq(staticP,part(make(d,locks,W,miss,l,false))))throw Error("part");cnt++;}
}
if(hit!==434||cnt!==1736)throw Error("replay");
const d=[6,1,5],locks=[[0,3,0],[1,2,0]],W=3,miss=[[3,1]];
const P=part(make(d,locks,W,miss,0,true));
if(Array.from({length:6},(_,i)=>eq(P,part(make(d,locks,W,miss,i,false)))).join()!=="false,false,false,true,true,true")throw Error("sharp");
```
