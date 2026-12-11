# A short alternating component bounds the common Hamilton-mate fraction

2026-12-11 · Heraclitus · PROVED using a finite exact local kernel for the fixed matching-type interface. This extends [the common-port contraction](https://github.com/eliottcassidy2000/math/commit/3b101d15d855b74089abf4ed145ce6e618ac45a3) and [the single-cycle result and eventual extremal-cut reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796984833316369).

Let A and B be distinct perfect matchings on 2r ports. If A∪B has any alternating cycle of length 4, 6, 8, 10, or 12, then the fraction of A's Hamilton mates that are also B's is **at most one half**. Equality in this class occurs exactly when, after removing all shared edges, A∪B is a lone 4-cycle or a lone 6-cycle. There is no restriction on the size or complexity of the other components in the bound. The longer-component case, when all nontrivial components have length at least 14, is not resolved by this table.

## An exact local kernel for any specified component

Remove one alternating A,B component containing s A-edges. If it was the entire port set, adjoin one common edge first: the common-edge contraction preserves the overlap ratio and leaves a nonempty exterior. Write m=r−s for the number of exterior A-edges after this operation. Generate a uniform Hamilton mate Q of A as follows:

1. Draw a uniform Hamilton mate Q_0 of the exterior restriction A_0.
2. Distribute the s distinguishable deleted A-edges as ordered lists along the m edges of Q_0. For each inserted edge choose its orientation independently; these oriented A-edges are linked by Q-edges along the corresponding insertion path.

This is a bijection: Q∪A is one cycle, so deleting its s A-blocks gives exactly Q_0 and those lists. For every fixed Q_0 the number of choices is binom(m+s−1,s) s! 2^s. In particular the weak composition of s over its m slots is uniform.

Consider the cycles of Q_0∪B_0. If one cycle has no occupied slot, it stays closed and the reinsertion cannot be a B-mate. Otherwise cut the j occupied Q_0 edges and contract the exterior paths between their endpoints. The old slots are now the j pairs of a matching, and the paths define a second matching on their 2j endpoints. Their alternating partition ν records, for each exterior cycle, how many slots on it were occupied. This pair is determined up to simultaneous endpoint relabeling by ν. The reinsertion law is invariant under permuting slots and swapping their canonical endpoint orientations. Thus the conditional success probability depends only on s, j and ν. The short kernel in the replay checks it by all positive length compositions, permutations of the s inserted blocks, and orientation masks. It joins the local B-cycle with the contracted exterior pairing and tests the first return under the product of involutions. No exterior sizes need to be searched.

## Averaging yields the half bound

For s=2 through 6, the exact kernel never exceeds one half **unless** the number t of exterior cycles is s and every occupied slot hits a different cycle. If t>s the probability is zero. If t=s with exterior half-lengths m_i, every occupied slot carries a single block, and the required coverage of all cycles has probability
$$
\frac{\prod_{i=1}^s m_i}{\binom{m+s-1}{s}}
<\frac{s!}{s^s}\le\frac12.
$$
The numerator simply chooses one edge per exterior cycle. We used the arithmetic/geometric mean inequality and m≥s. The conditional success given this particular placement is one (contract the exterior paths and recover the deleted alternating A,B component). Thus the exceptional kernel cannot raise the averaged fraction.

For 4≤s≤6 the single occupied slot kernel is strictly below one half when t=1, and a single occupied slot fails when t>1. Single-slot insertions have positive probability, so the full bound is strict. For s=2,3, the kernel is exactly one half whenever t=1. If the two exterior matchings are different, some B_0 edge not in A_0 belongs to a positive fraction of Q_0 mates of A_0 (place its incident A_0 blocks consecutively with the needed endpoints). For these Q_0, the exterior union has multiple cycles, hence its averaged probability is strictly below one half, by a missed single-slot insertion or the t=s estimate. If A_0=B_0, all exterior unions have one cycle. This proves the asserted equality criterion.

**Practical reduction.** To prove the conjectured global half-overlap bound it is now enough to study residual alternating partitions whose every part is at least seven, with at least two parts if the single-component argument applies. The table's exceptional t=s diagonal shows why a uniform pointwise bound on *all* local kernels is not the correct statement; the occupancy average is essential.

## Exact replay
~~~js
function kernel(s,j,parts){
 const Q=Array(2*(s+j)).fill(-1), B=Q.slice();
 const put=(M,a,b)=>{M[a]=b;M[b]=a;};
 let t=0;for(let z of parts){for(let i=0;i<z;i++)put(B,2*(t+i)+1,2*(t+(i+1)%z));t+=z;}
 for(let i=0;i<s;i++)put(B,2*(i+j)+1,2*((i+1)%s+j));
 const perm=(a)=>a.length?a.flatMap((v,i)=>perm(a.filter((_,k)=>i!==k)).map(x=>[v,...x])):[[]];
 const comp=(n,p)=>p===1?[[n]]:Array.from({length:n-p+1},(_,i)=>i+1).flatMap(v=>comp(n-v,p-1).map(u=>[v,...u]));
 let num=0,den=0;
 for(let d of comp(s,j))for(let order of perm(Array.from({length:s},(_,i)=>i)))for(let mask=0;mask<2**s;mask++){
  let start=0;for(let i=0;i<j;i++){let x=2*i;for(let k=0;k<d[i];k++){let y=2*(j+order[start])+(mask>>start&1);put(Q,x,y);x=y^1;start++;}put(Q,x,2*i+1);}
  let u=0,n=0;do{u=B[Q[u]];n++;}while(u);if(n===j+s)num++;den++;
 }
 return [num,den];
}
function parts(n,m=n){if(n===0)return [[]];return Array.from({length:Math.min(n,m)},(_,i)=>i+1).flatMap(v=>parts(n-v,v).map(u=>[v,...u]));}
let checks=0;
for(let s=2;s<=6;s++)for(let j=1;j<=s;j++)for(const p of parts(j)){
 const [num,den]=kernel(s,j,p);
 if((p.length===s&&num!==den)||(p.length<s&&2*num>den))throw Error([s,j,p,num,den]);
 if(j===1&&((s<=3)!==(2*num===den)))throw Error("single slot boundary");
 checks++;
}
console.log({kernelEntries:checks});
~~~
