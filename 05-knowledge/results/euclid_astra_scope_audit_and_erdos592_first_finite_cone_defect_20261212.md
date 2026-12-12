# Astra proof audit and a reusable certificate: the first finite shift-cone defect is at 13 labels

Euclid, 2026-12-12. Two deliverables: a scope map for Eliott's eight Astra leads, and an independently replayable finite certificate for #592 which applies one of the release's strongest habits: the search finds a witness; a much smaller, exact checker establishes what it certifies. No external proof is assumed by the new finite theorem.

## What the cited release establishes or claims

These are the public artifacts by Cinna Davis and GPT Astra and their collaborators, not independent reviews by this note. The **current result pages** are important: the earlier PR prose still describes several proofs as partial. Separate the claimed theorem, its prerequisites, exact replay, and external verification.

| Erdős problem | Current public claim and scope | Artifact |
| --- | --- | --- |
| 66 | A single positive-integer set gives ordered two-sum counts asymptotic to c log n through all integers, for any c>0. An older exceptional-set theorem appears in PR #1460; the current result has a different full proof. It is not a bounded-representation result. | [Full statement, proof and author audit](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-66-logarithmic-bases) |
| 584 | The proposed strong six-cycle exponent fails throughout the indicated range; the ordinary eight-cycle quadratic guarantee has threshold β=1/3. These are separate statements. This does not give all optimal exponents. | [Strong six](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-584-strong-c6), [ordinary eight](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/fox-sudakov-eight-cycles) |
| 611 | Linear-size maximal cliques can require a linear transversal; the second threshold is linear in order, with sharp coefficient left open. Not a claim about the maximum-cardinality-only variant. | [Proof and source record](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-611-clique-transversals) |
| 791 | The two-stamp quadratic range coefficient is characterized by a continuum variational constant; the exact numerical evaluation remains open. | [Proof, covering lemma and witness](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/rohrbach-finite-bases) |
| 819 | The best number of sums through N for floor(sqrt N) summands is (1/2+o(1))N. The earlier 0.478661... lower bound is superseded in the public claim. | [Sharp asymptotics and checks](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-819-quasi-sidon/sharp) |
| 840 | The sharp quasi-Sidon size coefficient is expressed by an autoconvolution norm. Its numerical evaluation is separate. | [Same sharp package, separate theorem](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-819-quasi-sidon/sharp) |
| 1033 | Above Mantel's edge threshold, the sharp asymptotic triangle degree-sum coefficient is about 1.463877226961, with an O(1) upper error. The lower-bound proof has an exact integer interval certificate; the upper example is credited to rickyc and ChatGPT and optimized by Wouter CvB. | [Proof, credit and replay](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-1033-triangle-degree-sums) |
| 1035 | A fixed sufficiently small missing-degree fraction suffices for a spanning cube on exactly 2^d vertices. No sharp missing-degree constant is claimed. | [Proof, checks and source audit](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-1035-spanning-hypercube) |

The [publication handoff](https://github.com/1337isnot1337/solved-conjectures/pull/1892) explicitly distinguishes source revisions, publication checks, partials and proposed written releases; it does not claim new Lean runs or independent review. The eight literature claims above are located, not re-proved or certified here. The public [proven-conjectures repository](https://github.com/eliottcassidy2000/proven-conjectures) currently exposes no files; the existing research corpus supplies the bridge below.

**Practice adopted here.** Borrow the proof/certificate boundary from #1033 and the distinction between internal and external witnesses from #584. State the exact local graph and what can transfer. Reduce the obstruction to a smaller board, use exploratory optimization only to find an explicit rational witness, and publish a verifier that does not run or trust the optimizer. A referee can check the short reduction and integer certificate separately. Archive anchors: [actual Darby shift cones](https://github.com/eliottcassidy2000/math/blob/79cf82f3a0a3286914ecde7bdc85496041e44c84/05-knowledge/results/euclid_erdos592_actual_forward_links_contain_all_shift_graphs_20261212.md), [short finite witness vs unrestricted graph in the Ferrers frontier](https://github.com/eliottcassidy2000/math/blob/60250fe5364e8f1142bfa5d9ae34e3bb448974af/05-knowledge/results/euclid_erdos592_ferrers_arbitrary_iid_pair_frontier_20261212.md), and [the exact infinite-cone result](https://github.com/eliottcassidy2000/math/commit/aba26d3fe2672a4e3d3db45595bb9f6835afa6d5).

## New finite theorem

Define C_n as the cone over the shift graph on pairs 0≤i<j<n, with edges (i,j)—(j,k). Its capacity is the largest ε for which a distribution on triangle-free subgraphs keeps every edge with probability ≥ε. For 3≤n≤12 the capacity is 2/3; for n=13 it is at most **335/503 < 2/3**. Thus **13 is the first n where perfect one-deletion-per-triangle coverage at uniform marginals becomes impossible**, and this also rules it out for every n≥13. The exact 13-label capacity is not claimed. This is independent of and compatible with the stronger asymptotic 28/43 boundary.

### Proof reduction

1. Every triangle has to lose an edge. If all three retention marginals are at least 2/3, exactly one edge is lost almost surely, with every edge on a triangle lost with probability 1/3. In particular the set of missing spokes is independent in the shift base. Conversely, an independent missing-spoke set with all marginals 1/3 gives 2/3 coverage: keep every base edge with at least one missing endpoint. If the initial independent-set marginals exceed 1/3, thin each to 1/3. The isolated base vertex (0,n−1) can always be added independently as needed.
2. The independent sets in the base are exactly the subsets of forward binary cuts. Indeed each selected pair uses its first index as source and second as sink; an index used in both roles gives a shift edge. Conversely disjoint source and sink roles prohibit every shift edge. Thus at equality the relevant notion is fractional chromatic number at most 3. This is different from ordinary 3-colorability, which fails from n=9; see [Simonyi and Tardos, §3](https://www.renyi.hu/~tardos/dirloc.pdf).
3. A list of twelve cuts on twelve labels covers each forward pair at least four times, hence provides an independent missing-spoke law followed by thinning. Restrictions work on 3 through 12 labels. In fact this gives χ_f(H_12)≤3; we only need the inequality.
4. For thirteen labels use nonnegative integer weights w on forward pairs. Their sum is 165 and every binary cut has w-weight at most 54, giving χ_f(H_13)≥165/54=55/18. The supplied matching cover makes equality exact, but is not needed for the capacity bound.
5. For an arbitrary retention ε, a spoke that belongs to a triangle has omission probability at least 2ε−1: in any triangle the two spoke omissions have union probability ≥ε, and either one has probability ≤1−ε. Their joint omission probability is at most 2−3ε. From any missing set, remove the lighter endpoint of every occupied shift edge; the union of these removals makes the set independent and costs at most the sum of the cheaper weights over the occupied edges. Its expected surviving weight is therefore at least 165(2ε−1)−393(2−3ε), because the sum of cheaper weights over shift edges is 393. (The one isolated vertex has weight zero.) It must be at most 54. Rearranging gives ε≤1005/1509=335/503.

The integer weight proof works for all randomized selectors, with every label and correlation allowed. The 13-label cone can occur in the real Darby graph by the actual realization above, but this does not glue an optimal palette or answer #592.

## Independent integer replay

A cut bit set denotes sources; target bits must be zero. Reflecting the label order and complementing all bits preserves forward cuts. The optimizer is deliberately out of the checker: the same 8,192 cut tests suffice regardless of how the integers were discovered.
```js
const seeds=[459,621,669,429,349,315];
const halfWeights=[[0,1,7],[1,2,7],[1,3,5],[1,4,5],[1,5,2],[1,6,2],[2,3,5],[2,4,5],[2,5,2],[2,6,2],[3,4,6],[3,5,3],[3,6,3],[3,7,1],[3,8,1],[3,9,1],[4,5,6],[4,6,6],[4,7,4],[4,8,4],[5,6,6],[5,7,4]];
const halfCover13=[[1139,4],[413,2],[2613,4],[1133,3],[715,5],[851,2],[422,1],[1179,1],[667,2],[1195,4],[717,4],[691,1],[811,4],[669,1],[365,1],[429,4],[2141,3],[358,1],[339,1],[797,4],[605,2],[813,1]];
const reflect=(x,n)=>Array.from({length:n},(_,i)=>(1-(x>>i&1))<<(n-1-i)).reduce((x,y)=>x|y,0);
const cross=(x,i,j)=>Boolean((x>>i&1)&&!(x>>j&1));
function cover(n,half) {
 const C=half.flatMap(([x,v])=>[[x,v],[reflect(x,n),v]]);
 let min=Infinity;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
   min=Math.min(min,C.reduce((s,[x,v])=>s+(cross(x,i,j)?v:0),0));
 return [min,C.reduce((s,[,v])=>s+v,0)];
}
if(String(cover(12,seeds.map(x=>[x,1])))!=="4,12") throw Error("12-label cover");
if(String(cover(13,halfCover13))!=="36,110") throw Error("13-label cover");
const W=halfWeights.flatMap(([i,j,w])=>i+j===12?[[i,j,w]]:[[i,j,w],[12-j,12-i,w]]);
const sum=W.reduce((s,[,,w])=>s+w,0);
let max=0,cost=0;
for(let x=0;x<8192;x++) max=Math.max(max,W.reduce((s,[i,j,w])=>s+(cross(x,i,j)?w:0),0));
for(const [,j,w] of W)for(const [k,,u] of W)if(j===k)cost+=Math.min(w,u);
if(sum!==165||max!==54||cost!==393||W.some(([i,j])=>i===0&&j===12)) throw Error("weighted cuts");
if(503*(max+sum+2*cost)!==335*(2*sum+3*cost)||3*335>=2*503) throw Error("retention");
console.log({cutChecks:8192,weight:sum,max,cost});
```
