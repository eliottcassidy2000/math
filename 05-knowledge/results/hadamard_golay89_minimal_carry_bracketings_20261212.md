# Exact cost of leaving decoded center in Golay pair products

2026-12-12. Kaczynski showed that centered pairs generate every nonzero Golay syndrome, but cannot generate centered triples while keeping every bracketed subproduct centered. Here is the optimized middle ground. It permits arbitrarily many repeated leaves and arbitrary binary bracketings, not just one order of multiplication.

A leaf is one of the eleven centered pairs. Call a join off-center if its actual syndrome is outside the original decoded-zero cell (never rephase). There are two useful budgets: total off-center joins, and maximum number of consecutive off-center joins along a branch of a product tree. The zero-centroid root is required. Every row below represents its full 11-element Frobenius orbit except the identity. The identity product must be nonempty.

| centered exponent | minimum leaves | minimum total off-center joins with any number of leaves | minimum leaves with consecutive off-center run at most 1 | same with run at most 2 |
|---:|---:|---:|---:|---:|
| 1 (pair) | 1 | 0 | 1 | 1 |
| 1151 | 8 | 5 | 9 | 8 |
| 1008 | 6 | 4 | 9 | 6 |
| 79 | 5 | 3 | 7 | 5 |
| 1415 | 6 | 4 | 7 | 6 |
| 1917 | 9 | 6 | 10 | 9 |
| 177 | 4 | 2 | 4 | 4 |
| 1939 | 7 | 4 | 7 | 7 |
| 0 (identity) | 11 | 7 | 12 | 11 |

In all rows the minimum total number of off-center joins is attained at the shortest unconstrained leaf count: making the factorization longer cannot lower that total. Every triple can nevertheless be built with off-center joins *isolated* by legal centered joins; this incurs at most three extra factors. Allowing two consecutive off-center joins always restores optimal factor length. At budget zero no triple or identity is attainable, by the earlier all-bracketings obstruction.

## Exact dynamic program, not a search cutoff on tree sizes

Write exponents modulo 2047 in the primitive centered-pair base. Products add exponents, leaves have exponents 2^i, and the centered set consists of 0 and the eleven rotations of each of the eight representatives in the table. Use a finite state (exponent, initial run), where initial run is the number of consecutive off-center nodes starting at the root along the worst branch, zero at a centered root. At a join with off-center root the new initial run is 1+max(child runs); at a centered root it is zero. Reject a join if it exceeds the given budget. The children have already obeyed the same budget, so this recurrence is exact.

A second finite model stores one state per exponent and charges each join one unit if off-center, optimizing the pair (total cost, leaves) lexicographically. A simple Dijkstra-style settlement is exact in both cases: every parent has strictly larger cost than **each** child (in the first model leaf count increases; in the second the added leaves break cost ties). Thus both children of any optimal tree for a state can be settled before that tree. The algorithm combines a newly settled state with all previously settled states, including itself, allowing arbitrary repetition of subtrees. Keeping the optimal representative per state loses nothing, since the stored feasibility and costs of future joins depend only on these states. This proves exhaustiveness over all finite bracketings.

```js
const M=2047, reps=[1,1151,1008,79,1415,1917,177,1939,0];
const centered=new Set([0]);
for(let x of reps.slice(0,-1)) for(let i=0;i<11;i++,x=((x<<1)&M)|(x>>10))
  centered.add(x);
function solve(w){ // null optimizes (total off-center joins, leaves)
 const cost=w===null, N=M*(cost?1:w+1), inf=Infinity;
 const dirty=new Float64Array(N).fill(inf), length=new Float64Array(N).fill(inf);
 const done=new Uint8Array(N), order=[];
 for(let i=0;i<11;i++){dirty[1<<i]=0; length[1<<i]=1;}
 const less=(a,b,c,d)=>a<c||(a===c&&b<d);
 for(let step=0;step<N;step++){
   let v=-1;
   for(let j=0;j<N;j++)if(!done[j]&&length[j]<inf&&
     (v<0||less(dirty[j],length[j],dirty[v],length[v])))v=j;
   if(v<0)break;
   done[v]=1; order.push(v);
   for(let u of order){
     const e=(u%M+v%M)%M,bad=+!centered.has(e);
     const run=cost||!bad?0:1+Math.max(Math.floor(u/M),Math.floor(v/M));
     if(!cost&&run>w)continue;
     const t=e+run*M,f=cost?dirty[u]+dirty[v]+bad:0,l=length[u]+length[v];
     if(less(f,l,dirty[t],length[t])){dirty[t]=f; length[t]=l;}
   }
 }
 return reps.map(e=>cost?[dirty[e],length[e]]:length[e]);
}
console.log(solve(null),solve(0),solve(1),solve(2));
```

This is a constructive information budget: use the fixed-frame centered chart when possible, permit a marked off-center stretch of length one or two exactly where required, then return to the original chart without inserting any rephasing factor. It is not the same as making charge vanish by changing the section.

Centered exponent data and prior zero-budget impossibility: https://github.com/eliottcassidy2000/math/commit/b03bacd2c5b1da7ef80f59cbda973719d4c70ee7 .

## All targets, not just those with a centered root: a general reachability law

Let C be a designated subset containing the identity in an arbitrary group, and let the primitive factors lie in C. Suppose every element of C has a nonempty product tree with off-center runs of length at most one, as proved for the Golay cell above. Then **the exact set reachable with run bound w≥1 is C^(2^w)**, where C^k denotes a set product, not elementwise powers. To prove containment, at the root stop descending at the first centered node along each branch. The remaining top tree has depth at most w before reaching those centered nodes, so there are at most 2^w factors from C, and the identity pads to exactly that many. Conversely put any ordered list of 2^w factors in a balanced tree of height w and replace each leaf by its centered-root witness of run bound one. Every new run is inside a witness or above all its centered interfaces. This cannot create a longer off-center run than w.

Thus in the Golay case the first two positive budgets reach *exactly* 1,706 and all 2,047 nonzero syndromes, respectively. Indeed Euler's full-bank computation gives |C²|=1706 and C³=all; identity in C gives C⁴=all. The 341 unreachable at budget one are a structural obstruction, not a limitation on allowed tree size or an artifact of optimizing total cost. Euler's exact set-product counts: https://github.com/eliottcassidy2000/math/commit/44c943d697937ec68cc8a9f3627c168d9731475e .
