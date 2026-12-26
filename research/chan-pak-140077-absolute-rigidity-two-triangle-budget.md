# The absolute target 7·20011 forces rigidity

**Independent proof and audit.** A concurrent [public proof](https://github.com/eliottcassidy2000/each-problem/commit/7d83c1a50f7823a2b82add0e8faf6b6f13149b14) reports the same strong-budget census; the derivation here independently verifies the coefficients via a gap polynomial and includes the large-prime automorphism exclusion.

**Theorem.** Every tournament with precisely 140077 = 7·20011 directed Hamiltonian paths has trivial automorphism group, at every ambient order. In particular the nonrigid 7p compiler cannot cover every prime p. This is an obstruction to the symmetry lane, not a forbidden Hamilton count or a solution of the unrestricted Chan–Pak conjecture.

## Reduce to one named rotating block

An automorphism fixing an ordered Hamiltonian path is the identity, so the automorphism group order divides 7p. The prime p=20011 is checked by trial division. By Cauchy's theorem, nontrivial symmetry would include an element of order 7 or p. An orbit of length p induces a regular tournament on p vertices. It contains p(p²−1)/24 directed triangles: subtract the transitive triples, counted by their unique source, from the total triple count. By the positive odd-cycle packing formula for H in [Grinberg–Stanley](https://arxiv.org/html/2307.05569), H on that orbit is at least 1+2 times its triangle count, already greater than 7p. Induced monotonicity excludes the order-p option.

The [archived two-moving-orbit cutoff](https://github.com/eliottcassidy2000/math/blob/6bbbfd0e9b276b5ad3a78f5d25cc86c31faa608f/research/chanpak_two_rotations_two_fixed_vertices_cutoff_20261213.md) and [independent reduced replay](https://github.com/eliottcassidy2000/math/commit/93e73efeb085c7af28def09c796360fc9cdd6dd5) exclude two or more moving seven-orbits at p=20011 (the bare mixed-pair minimum is 671191). Alternatively the uniform cross-bank case is divisible by 49. Thus just one moving orbit exists. It is a homogeneous module, since every outside vertex is fixed. Each strong component is invariant (components are linearly ordered), and H multiplies across these components. The component containing the seven-module has H/7≥25, so primeness forces every other component to have H=1. The module is in this component; contract it to a marked vertex v of a strong quotient Q.

For b≥1 let A_b count spanning words in Q using every other vertex exactly once and v exactly b times, all consecutive arcs directed. Splitting actual Hamilton words at their maximal consecutive runs inside the module gives the bijection
    H(T)/7 = Σ_(b=1)^7 w_b A_b,
with interval circulant weights w=(25,234,954,2160,2880,2160,720), from [the archived profile](https://github.com/eliottcassidy2000/math/blob/6bbbfd0e9b276b5ad3a78f5d25cc86c31faa608f/05-knowledge/results/a000568_hidden_symmetry_20261115/TARGETS.md). For completeness, independent permutation/cut enumeration over 7! permutations verifies these weights: each invalid internal adjacency is a mandatory cut, each valid adjacency an optional cut. The other cyclic type, Paley, changes only 25 to 27, making every weight divisible by 3, so cannot give 20011. A1=H(Q). The singleton quotient gives 25, not our target.

## The zero and one triangle-matching cases

Every ordinary Hamiltonian word of a tournament, or repeated-v word, extends to a larger set by insertion of any new vertex x: scan the word to the first vertex beaten by x and insert immediately before it (or at the end). Its predecessor, if any, beats x. Deleting x recovers the original word. Thus every A_b is nondecreasing under arbitrary induced marked extension. In particular a repeated-v word with three v visits gives two directed cycles through v disjoint outside v. In each cycle, follow the portion outside v from its first outneighbor until its first in-neighbor; the crossing arc supplies a directed triangle through v in the same support. Conversely two such triangles can be concatenated at v and extended by insertion. Hence A3>0 iff the triangle link between the out- and in-neighbors of v has matching number at least two (and A_b=0 for all b≥3 if A3=0).

If A2=0 the target is a multiple of 25. Suppose A2>0 but A3=0. The bipartite link edges all meet a common endpoint w: two disjoint edges would be a matching, and two intersecting edges with different leaves force every other edge to contain their common point. Up to converse assume w→v. With L=N^-(v) minus w and R=N^+(v), we have L→R, L→v→R, and w→v. Every repeated-v two-visit word has the unique form
    L1 v R1 w L2 v R2,
where R1 is nonempty and ends in W_R={r:r→w}, L2 is empty or starts in W_L={l:w→l}, and the four named pieces are directed paths partitioning their respective shores. Write C_R for the ordered R covers with this end condition and C_L for ordered L covers with L2 nonempty and the stated start condition; let H_L,H_R be shore path counts (empty shore count 1). Then A2=(H_L+C_L)C_R.

Here H(Q)≥A2: delete the first v, and restore immediately before the first R-site. This is an injection because all L-sites beat all R-sites. For the opposite inequality split H(Q) words by the relative order of w,v and whether there is an R-site before w. If v comes before w, the word has L1 v R1 w L2 R2; insert v immediately before R2 (or at the end if R2 is empty). If w comes before v and R1≠empty occurs before w, insert v immediately before R1, giving the displayed repeated word. Each case injects into A2 separately. Otherwise w precedes v, with no R before w, giving exactly H(L+w)H_R. Splitting an L+w path at w expresses H(L+w)≤H_L+C_L. Splitting any H_R path just after its last member of the nonempty W_R gives C_R≥H_R. So the third class has cardinality ≤A2 as well. Therefore A2 ≤ H(Q) ≤ 3A2.

The target equation reduces to p=25H(Q)+234A2, hence 259A2≤p≤309A2 and A2≡14p (mod 25). At p=20011 this gives 65≤A2≤77 but A2≡4 (mod25), impossible. This argument is independent of shore sizes.

## Complete two-triangle strong-budget certificate

It remains to test A3>0. Mark two disjoint-outside-v directed triangles. They induce a strong five-vertex board, with v=0, arcs 0→1→2→0 and 0→3→4→0, and four free cross arcs. There are sixteen such labeled seeds; all possibilities covered. Build from these seeds only by *strong enlargement*: add one mixed vertex, or add a returning pair S→r→l→S. These moves are complete for reaching any strong superset of S: if there is no mixed vertex, all remaining vertices are uniform dominators or dominated relative to S, and strength requires a returning edge from the latter class to the former. Repeat until the entire quotient is reached. By induced monotonicity of the A_b, prune any chart whose weighted score exceeds p. Each extension retains the triangles.

Canonicalize by rooted isomorphism only: group nonroot vertices by their outdegree and orientation relative to v, order these groups by their invariant values, then lexicographically minimize the adjacency bit string over within-group permutations. Isomorphisms preserve both grouping invariants; equality of canonical strings is itself a rooted isomorphism. Thus the exact pruning and deduplication retain every possible target. The exhaustive result is:

| quotient order | surviving rooted types | minimum score | maximum score |
|---:|---:|---:|---:|
|5|7|4473|8069|
|6|70|8219|19257|
|7|57|13519|19975|
|8|0|–|–|
|9|0|–|–|

No 20011 score occurs. Since the only enlargement moves add one or two vertices and both orders 8,9 are empty, no later order can occur. This closes every possible strong quotient. No bound on original tournament order was assumed. The finite search tests a rigorously exhaustive set of 134 surviving rooted types rather than an ambient-order census.

## Independent word/slot formula

For every permutation u of the nonroot sites, mark each internal gap as normally legal when its endpoints form a directed arc, and root-legal when they form a directed two-step passage through v. The two external gaps are normally legal, and root-legal when the corresponding endpoint arc allows it. If a gap is neither, the permutation contributes zero. Otherwise a normally illegal root-legal gap is mandatory; a normally legal root-legal gap is optional. If there are d mandatory and f optional gaps, contribution to Σ_b A_b z^b is z^d(1+z)^f, discarding b=0 and b>7. There is no adjacent-root conflict: if adjacent gaps were both root-legal, the intervening site would both beat and lose to v. This separates repairing a broken adjacency from optionally inserting a root, and generalizes the [broken deletion register](https://github.com/eliottcassidy2000/math/commit/93e73efeb085c7af28def09c796360fc9cdd6dd5) to multiple root visits.

The independent permutation/slot formula agrees coefficientwise with the repeated-root subset recurrence on all 134 retained boards. The subset recurrence computes *all* candidates, including pruned ones, as exact integers at these sizes. The direct two independent counts matter because the shortcut of pricing only ordinary Hamilton-path insertions misses forced repairs.

## Reproduction (JavaScript)

```js
function search(cap){
const W=[0,25,234,954,2160,2880,2160,720];
function profile(A){
 const n=A.length,M=1<<(n-1),B=Math.min(7,1+((n-1)>>1)),D=new Float64Array(M*(B+1)*n),idx=(s,b,v)=>(s*(B+1)+b)*n+v;
 D[idx(0,1,0)]=1;
 for(let v=1;v<n;v++)D[idx(1<<(v-1),0,v)]=1;
 for(let s=0;s<M;s++)for(let b=0;b<=B;b++){
  if(b<B){let h=0;for(let v=1;v<n;v++)if(A[v]&1)h+=D[idx(s,b,v)];D[idx(s,b+1,0)]+=h}
  for(let v=0;v<n;v++){
   let h=D[idx(s,b,v)];if(!h)continue;
   for(let t=(A[v]>>1)&~s;t;t&=t-1){let u=t&-t;D[idx(s|u,b,32-Math.clz32(u))]+=h}
  }
 }
 let a=Array(B+1).fill(0);for(let b=1;b<=B;b++)for(let v=0;v<n;v++)a[b]+=D[idx(M-1,b,v)];return {a,q:a.reduce((z,x,i)=>z+x*W[i],0)};
}
function canon(A){
 const n=A.length,pop=x=>{let s=0;for(;x;x&=x-1)s++;return s},groups=new Map;
 for(let i=1;i<n;i++){let code=2*pop(A[i])+(A[i]&1);if(!groups.has(code))groups.set(code,[]);groups.get(code).push(i)}
 let G=[...groups.keys()].sort((a,b)=>a-b).map(k=>groups.get(k)),best=null,L=[0];
 function run(j){if(j===G.length){let z=0n;for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)z=(z<<1n)|BigInt(A[L[x]]>>L[y]&1);if(best===null||z<best)best=z;return}let t=G[j];function perm(k){if(k===t.length){L.push(...t);run(j+1);L.length-=t.length;return}for(let i=k;i<t.length;i++){[t[i],t[k]]=[t[k],t[i]];perm(k+1);[t[i],t[k]]=[t[k],t[i]]}}perm(0)}
 run(0);return best.toString(16);
}
function grow(A,mask){let n=A.length,B=A.slice();B.push(mask);for(let i=0;i<n;i++)if(!(mask>>i&1))B[i]|=1<<n;return B}
function pair(A){let n=A.length,B=A.map(x=>x|(1<<n));B.push(1<<(n+1),(1<<n)-1);return B}
let todo=Array.from({length:20},()=>new Map),seen=Array.from({length:20},()=>new Set),report=[];
function add(A){let n=A.length,r=profile(A);if(r.q>cap)return;let k=canon(A);if(seen[n].has(k))return;seen[n].add(k);todo[n].set(k,{A,...r})}
for(let m=0;m<16;m++){let A=[10,4,1,16,1],i=0;for(let u of [1,2])for(let v of [3,4]){if(m>>i++&1)A[u]|=1<<v;else A[v]|=1<<u}add(A)}
for(let n=5;n<20;n++){let count=todo[n].size;report.push([n,count]);if(!count&&!todo[n+1]?.size)break;
 for(let {A,a,q} of todo[n].values()){
  if(q===cap)return {A,a,q,report,profile};
  for(let m=1;m<(1<<n)-1;m++)add(grow(A,m));
  add(pair(A));
 }
}
return {report,A:null,boards:todo.flatMap(m=>[...m.values()])};
}
const r=search(20011);
if(r.A!==null||JSON.stringify(r.report)!=="[[5,7],[6,70],[7,57],[8,0]]"||r.boards.length!==134)throw Error("census");
function independent(A){let n=A.length,v=[...Array(n-1)].map((_,i)=>i+1),ans=Array(8).fill(0);
 function perm(k){if(k<v.length){for(let i=k;i<v.length;i++){[v[k],v[i]]=[v[i],v[k]];perm(k+1);[v[k],v[i]]=[v[i],v[k]]}return}
 let free=0,forced=0;
 for(let i=0;i<=v.length;i++){let a=v[i-1],b=v[i],normal=i===0||i===v.length||((A[a]>>b)&1),splice=(i===0||(A[a]&1))&&(i===v.length||((A[0]>>b)&1));if(!normal&&!splice)return;if(!normal)forced++;else if(splice)free++}
 let c=1;for(let j=0;j<=free;j++){if(forced+j>0&&forced+j<=7)ans[forced+j]+=c;c=c*(free-j)/(j+1)}
 }perm(0);return ans;
}
for(let {A,a} of r.boards){const b=independent(A);if(a.slice(1).some((x,i)=>x!==b[i+1])||b.slice(a.length).some(x=>x!==0))throw Error("independent mismatch")}
for(let d=2;d*d<=20011;d++)if(20011%d===0)throw Error("not prime");
```

## Scope and next test

The direct obstruction is exactly to nontrivial symmetry of realizations of 140077, including large prime-order automorphisms; it neither proves nor excludes a rigid realization. Starting from a triangle matching of size k and using the monotone budget is a reusable all-order search kernel for larger p. An independent archive route uses [forced shuffle growth](https://github.com/eliottcassidy2000/math/blob/a89fb92bd5dc05b2d1bd8d96ae47a1144d1ee938/05-knowledge/results/session214_chan_pak_combined_proof_20261107/README.md), with no need to invoke its stronger multiplicative gap in this census. The mixed-word slot polynomial is a literal marked gluing law, and quotient symmetry is not an unmarked tournament-count invariant.
