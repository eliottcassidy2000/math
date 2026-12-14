# Fixed-chart rounding is a closure problem, and two signed margins are already hard

[Hadamard's single-margin rounding](https://github.com/eliottcassidy2000/math/blob/b11dcc4fd75cdeb19afdb33848961752f63fab3c/research/gilbreath_overlapping_wheel_spans_cycle_inverse_20261214.md) uses one common threshold on the real potentials. The entire set of coordinatewise roundings is more expressive and has an exact graph description. It also gives a sharp complexity distinction: one aggregate signed inequality admits the LP and rounding argument, whereas **two arbitrary signed inequalities are strongly NP-complete** even with dense coefficients ±1 in the physical driver perturbations, constant numerical wheel, constant gap size, and constant radius.

## Exact near-cell roundings

Fix a real feasible potential z in an integer difference system z_v−z_u≤c_(uv). Write z_i=b_i+f_i with b_i=floor(z_i), 0≤f_i<1. A coordinatewise integer rounding has the form b_i+epsilon_i with epsilon_i∈{0,1}, epsilon_i=0 if f_i=0. Real feasibility implies b_v−b_u≤c_(uv). A constraint with strict inequality on the floors is automatically safe: one more unit fits. A tight floor constraint is exact after rounding iff

    epsilon_v ≤ epsilon_u.

Thus select the allowed upper-rounded sites as an **implication-closed set**. Condense strongly connected implications to a poset; with the order taken toward forced sites, its legal sets are ideals avoiding pinned lower rounds. Real feasibility also gives f_v≤f_u on these edges, so common-threshold rounding selects a nested chain of legal ideals, not necessarily all of them. With two independent fractional coordinates equal to 1/2, common thresholds always round them equally, while a legal independent choice can round exactly one upward and improve their difference.

For a single signed score, the best near-cell rounding is therefore weighted maximum closure. Give each vertex its score increment on an upper round, add source capacities for positive weights and sink capacities for negative weights, and assign each implication edge capacity larger than the sum of absolute weights. A minimum cut gives the maximum-score ideal; fixed lower rounds are pinned to the sink. Hadamard's shared-phase averaging already guarantees a compatible rounding with at least the old one-score value; the closure computation finds the optimum in this near-cell set. This is a local decoder, not a claim that every optimum of the full physical domain lies near a given fractional point.

## Strong hardness for two dense signed driver scores

Reduce [CLIQUE](https://cgi.di.uoa.gr/~sgk/teaching/grad/handouts/karp.pdf) on a simple graph H with target t≥2. Use binary variables x_v for vertices and y_e for edges, with y_(uv)≤x_u and y_(uv)≤x_v. Ask simultaneously for at most t vertices and at least binom(t,2) edges. The conditions are equivalent to a clique: t vertices support at most that many edges, with equality only for a complete induced graph.

To realize this inside the physical span model, make every variable X the **middle prefix potential** of a two-driver block; fix the prefix at each block boundary to zero. The normalized potentials are 0,X,0, so the actual perturbations are (WX,−WX) on the fixed zero-residue wheel chart. Give each driver baseline half-gap 2W and radius W. A pair of exact interval bounds supplies 0≤X≤1 (an anchored interval with physical bound [0,W] suffices), and positivity is automatic. The implication y_e≤x_v is just one overlapping signed span inequality between their middle prefix positions: use an upper or lower bound zero depending on the order.

The first aggregate score uses (+1,−1) on each edge-variable pair (counting 2W y_e), and (+1,+1) on each vertex-variable pair (zero). Its lower threshold is 2W binom(t,2). The second uses (−1,+1) on each vertex-variable pair (counting −2W x_v), and equal signs on each edge-variable pair (zero), with lower threshold −2Wt. Thus both rows are dense ±1 in *driver* coordinates, not sparse quasi-linear potential objectives. The construction uses only constant driver size and radius even with W=3 (the mod-3 test is automatic at the chosen chart), and all remaining thresholds have polynomial magnitude. Membership in NP follows from the integer perturbation as witness. This proves strong NP-completeness for arbitrary pairs of signed scores in the fixed-chart model. It does **not** prove the same hardness for the special two rows that must arise from one valid periodic fold sheet, or for actual consecutive primes.

Simplest fractional counterexample: H is the four-cycle and t=3. Set all vertex and edge variables to 3/4. Both signed quotas hold with equality; no integer perturbation can meet both. The obstruction is not a change of wheel phase, but the shared selection of a vertex set across two quotas.

Archive moves: [the Ferrers/Chan–Pak independent referee](https://github.com/eliottcassidy2000/math/blob/8d7f51a4ccf60134c33bc803f70bea8c6d4bc1b7/05-knowledge/results/chanpak_second_gap_20261115/independent.cpp) suggested distinguishing one witness from agreement over the full restricted fiber; the [Ogg/triangular audit](https://github.com/eliottcassidy2000/math/blob/339f7e08a4f8ed70c9ec41385daf9acf829e750b/05-knowledge/results/ogg_triangular_chowla_20260927_audit.md) suggested checking whether a sign is retained, rather than carrying only its magnitude; and the [permutohedral tournament nerve experiment](https://github.com/eliottcassidy2000/math/blob/a4a395abfe495859acd3bc6b766d4f460d262368/04-computation/nerve_permutohedron.py) suggested the difference between a selected chain of rounds and the entire feasible cell. No results about those separate problems are inferred.

Replay: 8,192 rounded vectors checked against the implication rule and all 256 binary assignments checked on the four-cycle gap.

```js
let seed=29,checked=0,good=0;const rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>12)%m);
for(let j=0;j<128;j++){
 let n=6,z=[0,...Array.from({length:n-1},()=>rand(25)-12)],b=z.map(x=>Math.floor(x/4)),E=[];
 for(let j=0;j<16;j++){
  let u=rand(n),v=rand(n);E.push([u,v,Math.ceil((z[v]-z[u])/4)+rand(2)]);
 }
 for(let h=0;h<1<<n;h++){
  const e=z.map((_,i)=>h>>i&1);
  let physical=z.every((v,i)=>v%4!==0||e[i]===0)&&E.every(([u,v,c])=>b[v]+e[v]-b[u]-e[u]<=c);
  let ideal=z.every((v,i)=>v%4!==0||e[i]===0)&&E.every(([u,v,c])=>b[v]-b[u]!==c||e[v]<=e[u]);
  if(physical!==ideal)throw Error("rounding ideal");checked++;good+=physical;
 }
}
const C=[[0,1],[1,2],[2,3],[3,0]];let witnesses=0;
for(let m=0;m<256;m++){
 const x=Array.from({length:8},(_,i)=>m>>i&1);
 const d=x.flatMap(z=>[z,-z]);
 const e=d.reduce((a,b,i)=>a+(i<8||i%2===0?b:-b),0);
 const v=d.reduce((a,b,i)=>a+(i>=8||i%2===0?-b:b),0);
 if(x.slice(0,4).reduce((a,b)=>a+b,0)*(-2)!==v||
    x.slice(4).reduce((a,b)=>a+b,0)*2!==e)throw Error("dense row");
 if(C.every(([a,b],j)=>x[4+j]<=x[a]&&x[4+j]<=x[b])&&e>=6&&v>=-6)witnesses++;
}
if(witnesses)throw Error("triangle unexpectedly exists");
if(checked!==8192||good!==1255)throw Error('census');console.log({checked,good});
```
