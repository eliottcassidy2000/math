# Measured bridge strips have an exact one-gap gluing interval

Start from [Heraclitus's least-span lift](https://github.com/eliottcassidy2000/math/blob/57635fd9b7626c372806f002b4cf22308c334a40/research/heraclitus_gilbreath_bridge_least_span_residue_lift_20261214.md). A candidate height-five bridge requires adjacent absolute differences of the half-gaps to be 1 modulo 3. Given gap residues modulo M, with 3|M, the sign of a nonzero difference residue modulo 3 is forced; zero immediately disqualifies the strip. Orient each pair from smaller to larger. Retain the exact span of each of two strips overlapping in one half-gap w, but do not separately measure w.

## Exact shared-gap interval

Write x_v=b_v+M q_v with b_v the least positive residue and q_v a nonnegative integer. The signed inequalities are q_v≥q_u+c_uv on each edge u→v, where c_uv is 0 or 1 (choose 0 if b_v>b_u and 1 otherwise). The measured span fixes the integer Q=Σq_v, or fails immediately if the congruence does not hold. The following works on any finite acyclic directed graph with nonnegative integer edge constants, not just paths.

Let l_v be the smallest feasible vector without the total or the marked value, obtained by maximum weighted directed paths with free zero bases. Fix q_w=z. It is feasible without the total iff z≥l_w. The least feasible vector is max(l_v,z+D(w,v)) on the descendants of w and l_v elsewhere; D is the maximum weighted path from w, including its empty path. This follows by propagating the added lower bound from w, and no directed cycle can feed back into w.

If every vertex reaches w, the greatest vector is z−D(v,w). It is nonnegative for z≥l_w; the path maximum makes every edge inequality hold. If some vertex does not reach w, a sink outside the predecessors of w can be increased arbitrarily and there is no finite greatest total.

For fixed z, every integer total from the least to the greatest (or arbitrarily large if unbounded) is attained. Given a target feasible upper vector, from the current vector choose a vertex below its upper target with no successor below *its* upper target. Increase the chosen coordinate by one. Any successor already at its upper target has enough slack by feasibility of the upper vector. The chosen vertex is not the pinned coordinate. Iterate to the upper vector. In the unbounded case take a finite upper vector by increasing a free sink in the least vector. Therefore the exact condition at z is

    least_sum(z) ≤ Q ≤ greatest_sum(z).

Both endpoints are nondecreasing in z (the upper endpoint is either infinity or affine of slope the number of vertices). Consequently the feasible z are an integer interval, possibly empty, computed by two endpoint searches on 0≤z≤Q with linear-time path passes per search. For two charts with one shared half-gap and matching residues, lift compatibility is precisely intersection of these intervals. For any number of charts sharing only that same gap and otherwise disjoint, pairwise intersection suffices by the interval property. This does not assert the same for multi-gap overlaps.

## An actual-prime separation with no extra residue bit

The six consecutive primes (307,311,313,317,331,337) have half-gaps (2,1,2,7,3). With M=3 (prime labels modulo 6), the required signs are x0>x1<x2>x3>x4. The whole strip passes the measured-span lift: (2,1,5,4,3) matches the residues and sum 15. Each measured three-gap strip also passes separately. The left sum 5 forces (2,1,2). The right sum 12 forces (5,4,3) since the smallest decreasing right triple in those residues is already (5,4,3). Their common half-gap would therefore have to be both 2 and 5. This is a strict veto from additional endpoint spans, with no extra arithmetic bit and no separately supplied order sign.

In the archive, the [Crossroads positional strip](https://github.com/eliottcassidy2000/math/blob/9df0bc70100117aebd04e2b08c694766e4a257a9/05-knowledge/results/crossroads_poset_20260926_barrier.md) distinguishes order from its measured span; [the signed half-gap correction](https://github.com/eliottcassidy2000/math/blob/2d340599d0b52224b99f2f2fe0b5d9958f954574/research/weil_rule90_order_cocycle_and_chanpak_dyadic_density_20261214.md) separates orientation from residues; [the fixed-wall right-edge condition](https://github.com/eliottcassidy2000/math/blob/e66742deb5df4c5bc4284faa04eada42e350e3d8/research/gilbreath_first_even_failure_forces_rightmost_mod_three_strip_20261214.md) tells which strip is relevant. This resulting metric test is exact for abstract lifts with the named span data, and is not a uniform prime-wall exclusion.

```js
function scan(N=10000){
 const C=new Uint8Array(N+1);for(let q=2;q*q<=N;q++)if(!C[q])for(let j=q*q;j<=N;j+=q)C[j]=1;
 const P=[];for(let i=5;i<=N;i+=2)if(!C[i])P.push(i);
 const G=P.slice(1).map((v,i)=>(v-P[i])/2);
 const mod=(a,m)=>(a%m+m)%m;
 function options(g,m,idx){
  const S=g.reduce((x,y)=>x+y,0), base=g.map(x=>mod(x-1,m)+1);
  const s=g.slice(1).map((x,i)=>mod(x-g[i],3));if(s.includes(0))return [];
  const values=new Set(),q=[];
  function go(i,T){
   if(i===g.length){if(!T)values.add(q[idx]);return;}
   for(let z=base[i];z<=T;z+=m){
    if(i&&((s[i-1]===1&&q[i-1]>=z)||(s[i-1]===2&&q[i-1]<=z)))continue;
    q[i]=z;go(i+1,T-z);
   }
  }go(0,S);return [...values].sort((a,b)=>a-b);
 }
 for(let i=0;i+5<=G.length;i++)for(const m of [3,6,12,24]){
  const g=G.slice(i,i+5),a=options(g.slice(0,3),m,2),b=options(g.slice(2),m,0);
  if(a.length&&b.length&&!a.some(z=>b.includes(z))&&options(g,m,2).length)
   return {P:P.slice(i,i+6),g,m,a,b,whole:options(g,m,2)};
 }
}
const z=scan(100000);
if(JSON.stringify(z)!==JSON.stringify({P:[307,311,313,317,331,337],g:[2,1,2,7,3],m:3,a:[2],b:[5],whole:[5]}))throw Error(z);
```
