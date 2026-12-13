# Why the 1,1,1,5 tilings do not by themselves form a growth state

## The four fibers, exactly

A tiling here is a tournament with a directed Hamiltonian order marked, canonically relabeled so that the order is 1→2→…→n. The nonconsecutive arcs are its free bits. Forgetting the order leaves an unrooted tournament T. Its fiber has size H(T)/|Aut(T)|: the group acts freely on ordered Hamiltonian paths, and precisely its orbits yield the same normalized marked tiling. This is the convention in [the March tiling-class calculation](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e), distinct from counting an unlabeled graph's arbitrary root choices.

At n=4 take bits for 1→3, 1→4, 2→4, with 1 meaning forward. The eight words split as follows:

| Unrooted board | Sorted outdegrees | Words | H and automorphism order |
|:--|:--|:--|:--|
| Transitive | 0,1,2,3 | 111 | 1,1 |
| Cycle feeding a sink | 0,2,2,2 | 011 | 3,3 |
| Source feeding a cycle | 1,1,1,3 | 110 | 3,3 |
| Strong | 1,1,2,2 | 000, 100, 010, 001, 101 | 5,1 |

The strong board has two vertices of each of its two outdegrees. Its automorphism group is a subgroup of S₂×S₂ and has odd order (an involution would reverse a swapped pair), hence is trivial. For a cycle with a source or sink, the source or sink is forced onto the corresponding end, and the three remaining paths are rotated into one another. These are the four isomorphism classes, before any optional merging with the converse. Summing H/|Aut| gives eight; the two cyclic-side fibers are not single labeled paths.

## A recursive transfer that exposes exactly what is forgotten

Append one vertex after the marked path. Force an arrow from the old endpoint to the new vertex, and freely choose the other n−1 incident arrows. Therefore each marked tiling has 2^(n−1) children, and deleting the **last marked** vertex recovers the unique parent. At the unrooted level define the integer transfer
[
M(T,U)=rac{1}{|\operatorname{Aut}U|}
\sum_{v:U-v\cong T} H_{\mathrm{end}}(U,v),
]
where H_end counts directed Hamiltonian paths ending at v. This counts orbits of marked U paths whose prefix unroots to T. Row sums are 2^(n−1)H(T)/|Aut(T)|, column sums H(U)/|Aut(U)|. This is a weighted incidence between levels; it is not in general a Markov transition table for a fixed hidden spine.

Indeed the very first failure is already **4→5**. The strong parent has two tilings 000 and 100 whose marked last vertices have the same indegree and give the same distribution of new cyclic-triple counts. Yet when the eight children are unrooted, one particular five-vertex child occurs twice from 000 and three times from 100 (canonical child code 64 in the replay). Thus even adding terminal degree, or the whole triangle-count distribution for this step, does not make the unrooted process well defined. The coarser triangle read already fails for 000 against 010: their expected added cyclic-triple counts are 5/4 versus 7/4. In general the increment is binom(n−1,2)/4 plus half the indegree of the old endpoint: among other pairs both new arrows are free, while a pair touching the endpoint makes a directed triangle exactly when its other vertex beats the endpoint and loses to the newcomer.

**Lossless recursive state for this append rule.** Keep the terminal vertex orbit of T. Conditional on that pointed class, all extension choices are transported bijectively by any pointed isomorphism; the next state marks the newcomer. This is a minimal refinement among models that must produce that pointed next-state law: the child in which the new vertex loses only to the old endpoint occurs with positive probability for that endpoint orbit, and after deleting the marked newcomer its unique inneighbor recovers the orbit. This minimality assertion is for pointed outputs, not for regimes observing only an unrooted child. There is a two-end version: freely choose all arcs from the new predecessor and successor except the two forced end arrows. The two orders of attachment agree exactly when they use the same single bit on the pair of new vertices. The 2^(2n−1) final tilings count that bit once.

For the finite replay, the canonical code is the smallest binary integer over all relabelings, reading pairs in lexicographic order. Rows I–IV in code order (0,2,8,9) have sums 8,8,40,8; their 12 columns sum to (1,1,5,1,9,5,9,1,11,5,13,3). The actual 4×12 table is in the check below.

## Where arithmetic attachments differ

These gates operate on the numeric labels **of the marked path**, not on the unrooted tournament. This connects the [October graceful and square-sum exchange archive](https://github.com/eliottcassidy2000/math/blob/93d11d92b1f01fa0c9aa00a88497137cc262603c/05-knowledge/results/graceful_square_exchange_20261019.md) to the [November square-sum growth audit](https://github.com/eliottcassidy2000/math/blob/9a76b5a6fab7b620ee76ff834620fb2aa63a4823/05-knowledge/results/session148_square_sum_20261103/finite_audit/README.md).

* **Square-sum guard is local.** If a marked spine has square sums along all its edges, an append with numerical label l passes exactly when l plus the old endpoint label is square. For a permitted l there are still all 2^(n−1) tournament completions; this does not imply existence of a permitted endpoint at every stage. The older 28→29 result needs three removed path edges, reflecting the cost of re-marking rather than generating an extra orientation bit.
* **Graceful guard is not local in the same way.** Once the marked path uses all differences 1,…,n−1 on an interval, adding the next *larger* consecutive label without altering old edges forces an attachment at the minimum label (the new edge must have length n). It puts that minimum in the interior. More generally no batch of k≥2 consecutive labels above the old interval extends a graceful n-path while keeping its old path as one contiguous block, for n≥3. For k≤n every pair of new labels has difference <n, hence cannot be adjacent; at most two new vertices can attach at the old endpoints, and for k=2 both missing lengths n,n+1 would require the same old minimum. For k>n, the n missing lengths k,…,n+k−1 all need old-to-new edges, but there are at most two. This does not prohibit adding leaves to graceful trees, or changing old path edges; the older [two-color buffer and factorial graceful fibers](https://github.com/eliottcassidy2000/math/blob/c4f10435c2a269b569ad0811b799795369a1b9dc/05-knowledge/results/graceful_factorial_fibers_20261019/GRACEFUL_FACTORIAL_FIBERS.md) explicitly work with reconfiguration.
* **They cannot be the same perfect label guard.** On any consecutive interval of n≥3 nonnegative integers starting at a, let S=2a+n−1. The uniquely largest difference n−1 has sum S; difference n−2 can only have sum S±1. These cannot all be square-compatible: if S is a square it is ≥4 and neither neighbor is a square. So no graceful labeling of any tree on such an interval has square sums on every edge. More quantitatively, difference n−1−j has possible sums S−j,S−j+2,…,S+j. It is unavailable precisely when j is less than the distance from S to the nearest square of parity n−1−j. Every unavailable color forces a nonsquare edge in any graceful tree. On [1,n], this loses at least sqrt(n+1)−O(1) colors: the closest roots of either parity have distances in squared value ≤2√S+1, their distinct roots are ≥√S−2, and so the sum of the two distances is ≥2√S−4. Each parity contributes a count equal to its distance divided by two rounded down once n is large. This is a lower bound, not a construction attaining it.

The combined lesson is that the mark depends on the operation: a terminal orbit for orientation growth, a named endpoint for a square contact, and a retained difference inventory and possible re-marking for graceful growth. It is not a statement about unrestricted square-sum existence or a solution of the graceful-tree conjecture.

```js
function build(n,b){const A=Array(n).fill(0);let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let v=j===i+1||((b>>k++)&1);if(v)A[i]|=1<<j;else A[j]|=1<<i;}return A;}
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
function cyc(A){let z=0;for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++){const a=(A[i]>>j)&1,b=(A[j]>>k)&1,c=(A[k]>>i)&1;z+=a===b&&b===c}return z;}
function mark(A,v,b){const n=A.length,old=A.slice();let z=0,k=0;for(let i=0;i<n;i++)if(i===v||b>>k++&1)old[i]|=1<<n;else z|=1<<i;return old.concat(z);}
const perm=(n)=>{let out=[];const f=(p,m)=>{if(p.length===n)out.push(p);else for(let i=0;i<n;i++)if(!(m>>i&1))f(p.concat(i),m|1<<i)};f([],0);return out;};
function canon(A,P){let m=Infinity;for(const p of P){let b=0;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)b=2*b+((A[p[i]]>>p[j])&1); m=Math.min(m,b);}return m}
const reps=[],P=perm(5),T=perm(4),child=new Set;
for(let b=0;b<8;b++){
 const A=build(4,b), H={}, D={};
 for(let x=0;x<8;x++){const Z=mark(A,3,x),f=canon(Z,P);child.add(f);H[cyc(Z)]=(H[cyc(Z)]||0)+1;D[f]=(D[f]||0)+1;}
 reps.push({word:[0,1,2].map(k=>b>>k&1).join(""),s:A.map(pop).sort((a,b)=>a-b).join(""),key:canon(A,T),d:3-pop(A[3]),H,D});
}
const classes=[0,2,8,9], ns=[...child].sort((a,b)=>a-b);
const M=classes.map(i=>ns.map(j=>reps.filter(r=>r.key===i).reduce((a,r)=>a+(r.D[j]||0),0)));
if(JSON.stringify(M)!=="[[1,0,0,0,2,2,1,1,1,0,0,0],[0,1,0,0,0,0,3,0,0,1,3,0],[0,0,5,0,7,0,4,0,10,3,8,3],[0,0,0,1,0,3,1,0,0,1,2,0]]")throw Error("transfer");
console.log({reps,ns,M});
```
