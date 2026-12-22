# Free exact span changes the actual-prime prism optimum from 18 to 17

Extends [Fermat's actual eleven-gap optimum](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md) and [Parmenides's two-overlap cut](https://github.com/eliottcassidy2000/abstract-structures/blob/7f48341cb0070de97559b8bb1ca512479a3fe527/abstract-concepts/gilbreath-two-overlap-lengths-zero-sum-fine-wilf.md). One arbitrary wrong interval report; all ordered prime residues mod12 **and exact total span** are free, independently trusted. A read is a distinct contiguous half-gap sum.

## Contract the exact endpoint

Write H_i for the prefix of the L half-gaps. Between two candidates with the same span, the difference of the height vectors has identical endpoint coordinates, which are zero on normalizing at 0. Thus the difference code is the ordinary graph-height code on the graph identifying vertices 0 and L. Edges retain their physical labels even if now parallel. A full-span read becomes a useless loop. If this contracted graph has edge connectivity ≥3, three edge-disjoint paths from the contracted root to every site correct one arbitrary lie by majority. When a path traverses a physical edge ending at L instead of 0, subtract the known endpoint height; equivalently use the potential H'_i=H_i for i<L, H'_L=0, and subtract the known total from every read entering L. This is exact, not a new noise assumption.

For unrestricted positive tapes with prescribed modular gap data and fixed span that is allowed to vary between witness pairs, a nontrivial contracted cut can still change the apex: use Fermat's open linear chamber and perturb a sufficiently large base by q times a binary cut indicator on the heights, equal at endpoints. This preserves total while changing the apex. No uniform lower bound is implied for a particular tiny fixed total.

## The missing actual root obstruction

Fermat exhibited all singleton perturbations at original sites 0,...,L. For the interior L−1 sites the two tapes have identical span, so all their obstructions survive. The missing contracted singleton is the *pair of endpoints together*. Its witness must share every interior gap and the sum of the two extreme gaps, but change them separately, with all ordered residues mod12 identical.

Found actual such pairs by a sieve of primes below 60 million, matching interior gaps, total span and first two residues. Here are the exact consecutive-prime windows, confirmed independently by trial division at every intervening integer.

- L=5: starts 2789 and 4493, half-gaps (1,3,2,1,8) and (7,3,2,1,2), apex 5 and 3, raw span 30.
- L=11: starts 7719401 and 39341177, half-gaps (3,6,4,8,4,3,8,7,5,7,23) and (15,6,4,8,4,3,8,7,5,7,11), apex 7 and 1, raw span 156.

All physical interval sums differ exactly on intervals with one endpoint in {0,L} and one interior endpoint. The full-span loop agrees. Verification below.

Together with the cited interior witnesses these prove that every contracted vertex must have degree ≥3. A panel of fewer than ceil(3L/2) edges cannot correct the apex under one lie even when the two endpoint residues and span are trusted.

## Exact optima

L=5: unrestricted intervals need exactly **8** paid reads (K5 minus two disjoint edges, realized on original sites 0,...,4, with total span pinning 5). It is 3-edge-connected because singleton degrees ≥3 and every two-site cut has ≥4 edges. With lengths restricted to 2,3,4, the optimum remains 9: each of the four interior vertices had only three edges in the full prism, and their incident-edge union is all nine physical edges.

L=11: both unrestricted and restricted to lengths 2,3,4 need exactly **17** paid reads. Example:
```
[[0,2],[0,3],[0,4],[1,3],[1,4],[1,5],[2,4],[2,5],[3,7],[4,8],[5,9],[6,8],[6,9],[6,10],[7,9],[7,10],[8,10]]
```
The physical last vertex 11 is never read; its height is supplied by the span. This graph on 0,...,10 has min edge-cut 3. All 335 length-2/3/4 panels satisfying the contracted degree requirement and size17 are in fact 3-edge-connected. The histogram by the unique degree-four contracted site 0..10 is (53,0,5,12,40,84,84,40,12,5,0). The numbers using 0,1,2,3 edges to original site11 are 6,142,174,13.

## General upper bound for lengths 6k−1, k≥2

Begin with the 17-read graph on 11 sites above. Append disjoint triangular prisms on six sites at a time. At a boundary with old last site v, remove old edges (v−3,v−1),(v−2,v), and new local edges (0,2),(1,3). Insert four links from old v−3,...,v to the corresponding new vertices four indices to their right. This is the same four-port splice as Fermat's chain, and the old pair is present in the displayed base and at each newly appended prism's far end. Every new edge has length4; all other edges retain length2,3,4. A crossing cut splitting both old and new sides has ≥1 crossings in the retained old graph and ≥2 in the retained prism (its removed edges cannot both occur in a size-three cut). If only one side splits, each removed crossing is replaced by at least one new crossing. Uniform opposite sides cross four links. Hence the graph remains 3-edge-connected. After k−2 steps it has 6k−1 sites and 9k−1 paid reads, ignoring original site 6k−1 whose height is trusted. This meets the degree lower bound on unrestricted positive tapes; actual-prime necessity beyond k=1,2 still requires witnesses at all contracted singleton sites.

## Independent checks

```js
const fixtures=[
 {s:[2789,4493],g:[[1,3,2,1,8],[7,3,2,1,2]],a:[5,3]},
 {s:[7719401,39341177],g:[[3,6,4,8,4,3,8,7,5,7,23],[15,6,4,8,4,3,8,7,5,7,11]],a:[7,1]}
];
const prime=n=>{if(n<2||n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true};
const apex=g=>{while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));return g[0]};
for(const w of fixtures){
 let P=w.g.map((g,i)=>{let p=[w.s[i]];for(let x of g)p.push(p.at(-1)+2*x);
 for(let q=p[0];q<=p.at(-1);q++)if(prime(q)!==p.includes(q))throw Error("prime");return p});
 if(P[0].some((p,i)=>p%12!==P[1][i]%12)||w.g.some((g,i)=>apex(g)!==w.a[i]))throw Error("labels");
 let L=w.g[0].length;
 for(let i=0;i<=L;i++)for(let j=i+1;j<=L;j++){
 let changed=P[0][j]-P[0][i]!==P[1][j]-P[1][i];
 if(changed!==((i===0||i===L)!==(j===0||j===L)))throw Error("cut");
 }
}
let L=11,E=[];
for(let i=0;i<=L;i++)for(let j=i+2;j<=Math.min(i+4,L);j++)E.push([i,j%L,i,j]);
let d=new Uint8Array(L),r=new Uint8Array(L),C=Array(L).fill(0),uses=Array(4).fill(0),count=0;
for(let [a,b] of E){r[a]++;r[b]++}
function go(k,es){
 if(es.length>17||es.length+E.length-k<17)return;
 for(let i=0;i<L;i++)if(d[i]+r[i]<3||d[i]>4)return;
 if(k===E.length){
  for(let m=1;m<1<<(L-1);m++){
   let cut=es.reduce((s,[a,b])=>s+(((m>>a)^(m>>b))&1),0);
   if(cut<3)throw Error("disconnected degree certificate");
  }
  C[d.indexOf(4)]++;uses[es.filter(e=>e[3]===L).length]++;count++;return;
 }
 let [a,b]=E[k];r[a]--;r[b]--;d[a]++;d[b]++;es.push(E[k]);go(k+1,es);
 es.pop();d[a]--;d[b]--;go(k+1,es);r[a]++;r[b]++;
}
go(0,[]);
if(count!==335||C.join()!=="53,0,5,12,40,84,84,40,12,5,0"||uses.join()!=="6,142,174,13")throw Error("census");
```

## Three older connections

- [S151 marked path incidence and double-coset folding](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session151_spectrum_metagraph_20261103/incidence/INCIDENCE.md): fold vertices but retain multiplicities, not just edges of a simple quotient. Here physical parallel intervals are independently faultable and must not be collapsed.
- [S172 external carry read head](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session172_memory_dynamics_20261103/carry/NOTE.md): an exact previously hidden coordinate changes the observer quotient, not the underlying transition. The known total identifies the endpoints only for difference measurements.
- [S243 primorial crossing-gap offset-one repair](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-5110-primorial-crossing-gap-repair-and-brown-prime-power-inverse.md): the boundary two-bit predicate is not inferred from internal arithmetic. The previously missing endpoint-pair witness is likewise checked as actual prime adjacency.

Knowing the total span is a stronger side-information model. The number of coarse tests needed to supply an exact span is a separate resource question. This is an interior finite-prime result, not a Gilbreath leading-wall proof.
