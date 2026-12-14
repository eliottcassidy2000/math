# Crossing landmark quotas with unknown internal phases on convex atomic rails

Compare [laminar one-rail gluing](https://github.com/eliottcassidy2000/math/blob/dc253b060846376964a340b1d1b0299eacacc22a/research/gilbreath_laminar_fixed_span_wheel_decoder_20261214.md) and the [fixed-word symbolic flow inverse](https://github.com/eliottcassidy2000/math/blob/9ff3b7b35892a565198fc79569a8f419a282eaa1/research/gilbreath_fixed_wheel_word_overlapping_span_symbolic_radius_by_flow_slopes_20261214.md). This is an exact fixed-radius solver for crossing quotas with unknown internal phase words when all endpoints have fixed labels and the actual atomic banks coalesce to single rails.

**Atomic banks.** Partition by all quota endpoints. Fix one global wheel class and sign assignment. The exact landmark labels fix each atom's total, entrance phase, and exit phase. For each atom compute its true feasible plus-sum bank over all internal phase words, with local witnesses. Its minus sum is forced by its total. Merge intervals on the same W-rail only when consecutive or overlapping; do not fill holes. Suppose atom i's nonempty bank is one full progression b_i+W[l_i,u_i], endpoints in integer progression coordinates. If a bank is empty there is no solution.

**Crossing constraints.** Write P_i=b_i+W x_i for its plus value. Subtract the known b_i from every quota and round the endpoints after dividing by W. On an interval of atoms [a,b) one obtains L_ab≤Σ_(a≤i<b)x_i≤U_ab. An exact total itself must agree with the fixed endpoint labels; a minus quota also converts to a plus quota using the fixed total. Let X_j be the prefix sums of x_i. Every quota becomes a bound on X_b−X_a; every atom's interval is a bound on X_(i+1)−X_i. Add edges a→b of weight U_ab and b→a of weight −L_ab, likewise for atom bounds. Feasibility is exactly absence of a negative cycle. Shortest distances from an artificial source give integer potentials, which can be translated to X_0=0. Then use each resulting x_i to backtrack within its own true atom bank. These witnesses glue because entrance, exit, and total at each landmark are fixed. There is no Cartesian product of unknown phase words. If only h atoms have a union of rails, try one rail from each of those h banks and run the same solver; for at most B rails per holed atom, this costs at most B^h graph solves, not a product over all atoms.

The requirement on atomic banks is substantive: the abstract bank {0,2W} on one atom fails a quota of exactly W, although the convex hull on that same rail passes. This example tests the relaxation, not a claim that this bank arises in the actual prime array. Likewise, crossing span totals without fixed absolute landmark labels do not generally determine all atomic totals. This solves neither symbolic first-radius inversion with unknown words nor prime realization.

**Replay of the integer crossing layer.** 3,600 comparisons with complete box enumeration, 269 feasible. This checks the quotient solver and the common witness, not numerical atom-bank frequencies.

```js
let s=9385;
const rng=n=>(s=(Math.imul(s,1664525)+1013904223)>>>0)%n;
const inside=(x,a,b)=>x>=a&&x<=b;
function solve(L,U,Q){
 const n=L.length,e=[];
 for(let i=0;i<n;i++)e.push([i,i+1,U[i]],[i+1,i,-L[i]]);
 for(const [a,b,l,u] of Q)e.push([a,b,u],[b,a,-l]);
 const d=Array(n+1).fill(0);
 for(let i=0;i<=n;i++){
  let any=false;
  for(const [a,b,w] of e)if(d[b]>d[a]+w){d[b]=d[a]+w;any=true;}
  if(!any)return d.slice(1).map((x,j)=>x-d[j]);
 }
 return null;
}
function brute(L,U,Q){
 const n=L.length;
 const go=(i,a)=>i===n?Q.every(([j,k,l,u])=>inside(a[k]-a[j],l,u)):
  Array.from({length:U[i]-L[i]+1},(_,j)=>L[i]+j).some(y=>go(i+1,a.concat(a.at(-1)+y)));
 return go(0,[0]);
}
let ok=0,fail=0;
for(let t=0;t<3600;t++){
 const n=3+rng(4),L=Array.from({length:n},()=>rng(7)-3),U=L.map(x=>x+rng(4)),Q=[];
 for(let k=0;k<4;k++){const a=rng(n),b=a+1+rng(n-a),l=rng(13)-6;Q.push([a,b,l,l+rng(10)]);}
 const v=solve(L,U,Q);
 if(!!v!==brute(L,U,Q))throw Error(t);
 if(v){
  if(v.some((x,i)=>!inside(x,L[i],U[i]))||Q.some(([a,b,l,u])=>!inside(v.slice(a,b).reduce((x,y)=>x+y,0),l,u)))throw Error("witness");
  ok++;
 }else fail++;
}
if(ok!==269||fail!==3331)throw Error("census");
console.log({ok,fail});
```
