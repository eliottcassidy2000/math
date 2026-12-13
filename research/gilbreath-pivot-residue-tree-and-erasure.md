# Which binary hidden-switch banks pass a prime wheel?

**Exact about a specified binary switch bank, not about realization by primes.** [Gauss's earlier Hall formulation and packing law](https://github.com/eliottcassidy2000/math/blob/64fc418830292bed03013dc11fa1245a361d6770/05-knowledge/results/gauss_gilbreath_hidden_switch_latency_and_assignment_packing_20261212.md) works for arbitrary choice counts. For **two** choices there is a sharper graph test and an exact count, answering [the residue part of Ramanujan's question](https://app.slack.com/archives/C0CR5PHT4LR/p1797193156105739). Start from the [cap-ten pivot atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-cap-ten-admissible-pivot.md) and the [older state/source distinction](https://github.com/eliottcassidy2000/math/blob/9af189bd82e336e2e5b780cffaea2d2fcdaaaa0e/research/ramanujan_rule90_state_recovery_two_cells_and_decimation_staircase_20261213.md).

## Tree criterion and exact assignment count

Fix a prime p. Let C be the residue classes always covered by fixed sites or by a switch with both choices at the same residue. Remove C. On the remaining residue classes build a multigraph: a switch with two distinct remaining choices is an edge, a switch with just one remaining choice is a half-edge, and a switch with neither remaining choice is ignored. A chosen residue bank covers every class mod p iff each vertex outside C can be covered by some edge directed into it or a selected half-edge.

**Every switch assignment is p-admissible iff some connected component is a tree with no half-edge**, counting an isolated vertex as a tree. Such a component has one fewer edge than vertices, so every orientation leaves a hole. Conversely, each component with a half-edge can use it at its root and direct a spanning tree away from that root. A component with a cycle instead directs the cycle cyclically and trees away from it; parallel edges form a length-two cycle. These constructions cover every vertex, so one failing assignment exists. For arbitrary choices this is a Hall problem; binary pair sizes are what make the obstruction a literal missing-root tree. If the union is admissible, its missing residue is merely the isolated-vertex case. For example fixed offset 0 and one movable offset 2 or 4 are always admissible, while their union covers mod 3: its two missing-from-fixed residues form a single unrooted edge. The test is independent prime by prime. Primes exceeding the number of sites in one assignment cannot be covered.

**Count the failing assignments.** Give each of k binary choices probability 1/2 (including those irrelevant at p). For each surviving vertex v let d(v) count incident edges and half-edges. A set I of vertices can all be missing only if I is independent in the full-edge graph; otherwise an edge between two demanded missing residues must cover one. For independent I these events constrain disjoint switch sets, so the probability is 2^{-Σ_I d(v)}. The count of assignments covering all of F_p is therefore
```
2^k · Σ_(I independent) (−1)^|I| 2^(−Σ_(v in I) d(v)).
```
Thus the exact failing fraction is an independence polynomial with negative vertex weights. This is not obtained by multiplying over primes, since the very same choices occur in each arithmetic clock. A minimum-flip failure also has a direct matching formulation: cover the residual residue vertices with distinct switches, at cost 0 for using that switch's current option and 1 for its other option. Leave unmatched switches untouched. Any failing assignment implies such a matching, and a matching extends by leaving the rest untouched, so the minimum costs coincide.

## The depth-45 pivot: dynamics and arithmetic are different reads

For the [47-label pair 78↔82](https://github.com/eliottcassidy2000/math/blob/a872615feff8ce934b778fa61daa6fea5fb3163f/research/gilbreath-gap10-depth45-four-sharp-witnesses.md), the changed normalized gaps are 2,4↔4,2 at indices 14–15 (zero-based). The absolute-difference masks have supports {14,15}, {13}, {12,13}, empty at depths 0,1,2,3. The integer rows are exactly equal from depth 3 onward. The reflection has the same erasure time. Directly, the two depth-2 entries swap 0,2 with 2,0 and the immediate neighbors are both 1; this is the shortest explanation of erasure, not an inference from parity.

The occupied residue sets first distinguish the pivot at prime **31**: residue 78 mod 31 is already supplied by other labels, but 82 mod 31 adds residue 20. Through prime 47 the detecting primes are 31,37,41,47, even though both choices and their union remain admissible. The yes/no admissibility test cannot distinguish those two choices. If two switches have disjoint depth-r dependence windows and each individually erases at depth r, they erase jointly in any combination, because no output window sees both changes. Arithmetic admissibility of all those combinations must be tested separately by the residue trees (or supplied by a suitable admissible union). This does not claim arbitrarily many such switches at fixed raw gap cap ten.

The graph criterion and signed independent-set count were tested against all assignments of 50,000 deterministic small generated graphs:
```js
function replay(){
function check(n,E){
 const mask=(1<<n)-1;
 let comp=Array.from({length:n},(_,i)=>i), d=Array(n).fill(0), adj=Array(n).fill(0);
 const root=i=>comp[i]===i?i:(comp[i]=root(comp[i]));
 for(const [u,v] of E)if(u>=0&&v>=0){if(u===v)throw Error("normalize equal options first");comp[root(v)]=root(u);adj[u]|=1<<v;adj[v]|=1<<u;}
 const k=Array(n).fill(0);for(let v=0;v<n;v++)k[root(v)]++;
 for(const [u,v] of E){if(u>=0)d[u]++;if(v>=0)d[v]++;}
 const edges=Array(n).fill(0);for(const [u,v] of E)if(u>=0||v>=0)edges[root(Math.max(u,v))]++;
 const possible=k.every((v,i)=>!v||edges[i]>=v);
 let count=0;
 for(let T=0;T<=mask;T++){let pass=true,j=0,h=0;for(let i=0;i<n;i++)if(T>>i&1){if(adj[i]&T){pass=false;break;}j++;h+=d[i];}if(pass)count+=(j%2?-1:1)*2**(E.length-h);}
 let brute=0;for(let x=0;x<1<<E.length;x++){let covered=0;for(let j=0;j<E.length;j++){let v=E[j][x>>j&1];if(v>=0)covered|=1<<v;}brute+=+(covered===mask);}
 if((brute>0)!==possible||brute!==count)throw Error(JSON.stringify({n,E,brute,count,possible}));
}
let seed=12595;const rng=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n;
for(let k=0;k<50000;k++){const n=1+rng(7),m=rng(10), E=[];for(let j=0;j<m;j++){const u=rng(n+1)-1;let v=rng(n+1)-1;if(u===v&&u>=0)v=-1;E.push([u,v]);}check(n,E);}
return 50000;
}
console.log(replay());
```
