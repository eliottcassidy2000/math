# Top-degree twin-blowup fields form a metric independent-set cube

2026-12-22. Builds on [Erdős's twin-blowup maximal-rank compiler](https://github.com/eliottcassidy2000/math/blob/2e8b8895df996418a66011fa587fa3dd2a8a3283/research/erdos-project03-twin-blowup-maximal-inertia-rank-independent-set-compiler.md) and Hardy's quotient-pairing extension of the singular case, following the [M95339 residue-power and multipartite decomposition model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e138a7870de485d06b1c2c4a2c6a364686d612c4/research/heraclitus-project03-residue-power-gate-and-complete-multipartite-decomposition-census.md). The new object is the entire lattice geometry of the top-degree fields, not just their count. All fields here use the same named squarefree primes.

## Notation and theorem

Let B be a symmetric binary h×h quotient with modules of size n_i>=2, N=Σn_i, d=N-rank B. Let E be the eligible doubletons: e_i∈image B, and for a solution Bx_i=e_i the quotient pairing g_ii=x_i^T Bx_i is zero. Put g_ij=x_i^T Bx_j; this is well-defined modulo ker B. Let C be the simple graph on E whose edges are the nonzero off-diagonal g_ij. As in the preceding work, maximal rank fields K_R of degree 2^d correspond exactly to independent sets R of C, including R=empty.

For any nonempty finite family of these fields, write U=union R_j, J=intersection R_j, and a=|U\J|. Then, exactly,
    [intersection_j K_Rj : Q] = 2^(d-a),
    [compositum_j K_Rj : Q]   = 2^(d+a).
In particular the intersection/compositum exponent gap between two fields is 2|R△T|, and the codimension of the intersection is |R△T|, the ordinary Hamming distance. The top-field graph whose edges have intersection degree 2^(d−1) is the independent-set graph of C under one-bit toggles. It is an isometric median subgraph of the cube and can decode the conflict graph WITHOUT a distinguished all-free field.

## Proof in the marked binary square-class space

Represent each field by its radicand square-class subspace W_R⊂F_2^N, of dimension d. For a scalar column w let s_i be the XOR of its coordinates in module i and y=Bs. In every maximal branch, y is supported in R, and the two coordinates of each rigid doubleton i∈R equal y_i. All remaining modules are free. These linear conditions define W_R as the full d-dimensional space, not merely a chosen spanning tuple.

Every y supported in E lies in image B; every solution of Bs=y has, for i∈E, the fixed coordinate
    s_i=x_i^T y=Σ_(j∈E) g_ij y_j.
For y supported in an independent set R this gives s_i=0 on i∈R, so all such y occur in W_R. Moreover if i belongs to one member of the family and y is supported on J, then g_ij=0 for all j∈J, hence s_i=0. Therefore the common intersection of W_Rj consists of the subspace W_J with both coordinates set to zero at every i∈U\J: every union member is rigid in at least one R_j and since y_i=0 outside J both coordinates must vanish. On W_J these constraints are exactly one per such module, independently, because the free internal pair-flip vector is available there and s_i=0 is automatic. Thus dimension d-a.

For the sum, all vectors have y supported U and satisfy the same rigid relation at each i∈J. Conversely every y supported U is realized by sum of the individual branch lifts, since each coordinate appears in some R_j. At y=0, W_R∩W_empty is exactly the all-free space with its pair coordinates zero on R. Pair flips on the eligible modules are independent in W_empty, and the kernel coordinates s_i there are automatically zero on all E, so the sum of these subspaces over the family is W_empty with pair coordinates zero on J, of dimension d−|J|. This equals the entire kernel specified by the necessary common constraints at y=0. Thus dimension of the sum is d−|J|+|U|=d+a. Kummer duality identifies field intersection with subspace intersection and field compositum with subspace sum, proving both claims.

In fact there is a simultaneously marked coordinate realization. Let K_* be the common intersection of ALL top fields, let K^* be their compositum, let t=|E|. Then [K_*:Q]=2^(d−t), [K^*:Q]=2^(d+t) (all singleton branches and the empty branch occur). In the 2t-dimensional quotient W^*/W_* choose e_i to be the all-free pair flips and f_i a lift of y=e_i with both rigid entries 1 at i; use the independent free pair flips to set the coordinates 0 in every other eligible module j with g_ij=0. This normalization is possible because s_j=g_ji=0. No requirement on modules with g_ij=1. The two bases together form a basis of W^*/W_* (the y coordinates show independence). For every independent R,
    W_R/W_* = span{ e_i:i∉R } ⊕ span{ f_i:i∈R }.
Thus the actual maximal fields are coordinate t-planes, choosing one line per named pair, pulled back over the common field. The bilinear conflict matrix determines exactly which choices are jointly permissible. This is an actual marked coordinate transformation over F_2, not an assertion that arbitrary square-class coordinates have an intrinsic canonical basis.

## Unmarked reconstruction, median and pinning

All Hamming geodesics can be realized by removing the bits of R\T and then adding those of T\R. The coordinatewise majority of three independent sets is independent (if two adjacent vertices were both majority, one of the three sets would contain both). It is the unique common metric median. Thus the graph is median, including all cubes from subsets of a single independent set. The distance-one graph degree of R equals |R| plus the number of outside vertices having no neighbor in R; it is t iff R consists solely of isolated vertices. Hence any maximum-degree field can be chosen as the reference: symmetric difference with its isolated set identifies it with the all-free reference. Its t distance-one neighbors correspond to the t vertices of C. Two such neighbors have a common neighbor at distance two from the reference iff the corresponding pair is allowed (nonedge of C). This reconstructs C up to isomorphism from just the top-field intersection degrees, even if the original named primes or free reference are withheld. Distinct field collections carry exact graph constraints in their intersection lattice.

For Hardy's compressed compiler with t vertices and k=nullity(C), use h=t+k doubletons and invertible extended pairing, so d=h. The common intersection field degree is 2^k and compositum field degree 2^(2t+k), and the difference in their exponent budget is exactly 2t. These are intrinsic field degrees, not counts of different choices of labels.

## Finite replay

All 74 symmetric binary matrices of orders 1..3 (including singular cases), with every twin module a doubleton: construct W_R directly from the expanded linear conditions, retain max-rank branches, independently enumerate their subspaces. Checked 280 ordered field pairs and 222 nonempty families for both formulas. Reproducible:
```js
function rank(xs){let b=[];for(let x of xs){for(let i=b.length-1;i>=0;i--)x=Math.min(x,x^b[i]);if(x){b.push(x);b.sort((a,b)=>a-b)}}return b.length}
function pop(x){let k=0;while(x){x&=x-1;k++}return k}
for(let h=1;h<=3;h++)for(let k=0;k<1<<(h*(h+1)/2);k++){
let B=Array(h).fill(0),a=0;for(let i=0;i<h;i++)for(let j=i;j<h;j++,a++)if(k>>a&1){B[i]|=1<<j;B[j]|=1<<i}
let d=2*h-rank(B),sets=[];for(let R=0;R<1<<h;R++){let W=[];for(let x=0;x<1<<(2*h);x++){
let S=0,Y=0;for(let i=0;i<h;i++)if(pop(x>>(2*i)&3)%2)S|=1<<i;
for(let i=0;i<h;i++)if(pop(S&B[i])%2)Y|=1<<i;if(Y&~R)continue;
let good=true;for(let i=0;i<h;i++)if(R>>i&1){let b=Y>>i&1;if((x>>(2*i)&3)!==(b?3:0))good=false}if(good)W.push(x)}if(rank(W)===d)sets.push({R,W})}
for(let m=1;m<1<<sets.length;m++){let f=sets.filter((_,i)=>m>>i&1),U=f.reduce((v,o)=>v|o.R,0),J=f.reduce((v,o)=>v&o.R,(1<<h)-1);
if(rank(f[0].W.filter(v=>f.every(o=>o.W.includes(v))))!==d-pop(U^J)||rank(f.flatMap(o=>o.W))!==d+pop(U^J))throw Error("family")}
}
```

## Archive splices
- [Tree-cut tiling product fibers as matching median cubes](https://github.com/eliottcassidy2000/math/commit/6bc3ba2662f5ccbb54e297fbb7033de3210e2aa2) has the actual integral corner inverse for erased marked products. The new cube instead lives in the arithmetic subfield lattice: matching constraints there, independent-set constraints here, and both retain named independent toggles.
- [Hamming phase volume repaired by finite-field spreads](https://github.com/eliottcassidy2000/math/commit/773d5cc7a68e73eeb7e20e5adf83b71048c06e7f) separates counted tapes from actual subspace directions; here explicit pair planes provide genuine geometry, not a numerical Hamming coincidence.
- [June LRC relation lattice and independence polynomial](https://github.com/eliottcassidy2000/math/commit/9a786956fcd503b7b450d009ad17ec02aed2f322) retains joint constraint information rather than marginal moments. Here intersection degrees reconstruct the full graph, stronger than the top multiplicity alone.

This is finite multiquadratic structure under a prescribed Legendre graph, not a general field metric, polynomial-bit complexity reduction, global shtuka or solution of PH noncollapse.
