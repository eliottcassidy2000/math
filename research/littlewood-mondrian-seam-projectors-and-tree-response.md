# Mondrian seam sensitivity is a pair of spanning-tree projectors

This follows the [fixed-seam convexity result](https://github.com/eliottcassidy2000/math/blob/2eed4d4181a680e54ddd4390b7e21829d2680a89/research/mondrian-fixed-seam-uniqueness-and-complexity.md), and concerns fixed **maximal segments** in both axes, not just the rectangle adjacency graph. For the distinction between area flexibility and combinatorial equivalence see [Eppstein, Mumford, Speckmann and Verbeek](https://arxiv.org/abs/0901.3924).

## Linearized area moves

Fix the exterior rectangle, and a nondegenerate tiling with n named rectangles. Let w_i,h_i,a_i be widths, heights, and areas. Use integer incidence matrices B_x and B_y taking changes of internal vertical and horizontal seam coordinates to changes of widths and heights (boundary coordinates stay fixed). Write
`X=diag(sqrt(a_i)/w_i) B_x` and `Y=diag(sqrt(a_i)/h_i) B_y`.
The linearized area direction z, with z_i=δa_i/sqrt(a_i), is Xδx+Yδy. Both X and Y have full column rank: along each axis, any seam is connected by a path of strictly decreasing coordinates to the corresponding outer side, so a variation constant on edges and zero at the boundary vanishes.

Let u_i=sqrt(a_i)/sqrt(sum a_i). Both column spaces are perpendicular to u because the total area is fixed. Moreover XᵀY=B_xᵀB_y=0. This is the mixed derivative of the identity sum_i w_i h_i = exterior area: small ordered perturbations of the named seam coordinates preserve every junction and positive cell, hence still tile the exterior. Equivalently the mixed rectangle-corner terms cancel at every T-junction and crossing. Denote the two orthogonal projections onto the column spaces by P_x and P_y.

If the layout has c interior four-way crossings, then
`dim(im X)+dim(im Y)=n−1−c`.
Indeed, writing b for seam endpoints on the boundary and t for T-junctions, each internal maximal segment has two endpoints and exactly one segment terminates at every T-junction. Thus twice the number of internal segments is b+t. Euler's identity applied to the graph of all rectangle edges gives n−1=(b+t)/2+c, using vertex degrees 2 at exterior corners, 3 at boundary junctions and T-junctions, and 4 at crossings. Therefore
`I − u uᵀ − P_x − P_y`
is an orthogonal projector of **rank c**. For fixed total area, the image of the local area map has exactly c missing tangent directions. In fact it is locally a smooth submanifold, because the coordinate map has injective derivative of the same rank on a neighborhood with fixed combinatorics. No crossings implies that every sufficiently small fixed-total real area perturbation is locally feasible and splits uniquely into orthogonal width and height moves. A 2×2 grid has one crossing, and its exact missing condition is a_11 a_22 = a_12 a_21. A general statement about rational or integer perturbations does not follow.

## Response equals a weighted spanning-tree kernel

For the width minimizer, take the convex energy −sum_i a_i log(w_i). Its Hessian in seam coordinates is XᵀX. Differentiating the stationary equations when target areas change by z gives (XᵀX)δx=Xᵀz, so the normalized width response is P_x z. The height response analogously is P_y z. The differentiations define separate local minimizers even for directions that do not glue into a tiling; the residual rank above measures precisely their first-order compatibility loss on the fixed-total hyperplane.

Collapse the two exterior vertical seams to one root in the width incidence graph. Each rectangle is an edge, of conductance a_i/w_i². Then XᵀX is its reduced weighted Laplacian. Thus P_x is the symmetric weighted transfer-current projector: its diagonal is the probability of using the named edge in a conductance-weighted spanning tree, and its principal minors give joint inclusion probabilities via the [transfer-impedance theorem](https://arxiv.org/abs/math/0404048). Horizontal uses the other seam graph and conductances a_i/h_i². This is an identity of response matrices, not a sampling independence claim.

For the [published 42-rectangle layout](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean), the exact incidence check gives 21 internal vertical segments, 20 horizontal segments, and **no crossings**. Since every area is equal, u_i=1/sqrt(42). For **every named rectangle**, the two weighted tree inclusion probabilities therefore add to exactly **41/42**. The sum is valid on the original fixed-seam instance; it neither chooses seams for arbitrary inputs nor decides integer realizability. It does not imply P=NP.

## Exact seam replay

Insert the 42 input tuples from the pinned Lean definition of exampleRects, in coordinate order x0,y0,x1,y1. The replay also checks integer mixed-derivative cancellation on the incidence matrices.

```js
function check(R){
 const N=Math.max(...R.flat()),T=[new Map(),new Map()];
 for(const [a,b,c,d] of R){for(const [k,m,l,h] of [[0,a,b,d],[0,c,b,d],[1,b,a,c],[1,d,a,c]]){const L=T[k].get(m)??[];L.push([l,h]);T[k].set(m,L);}}
 const G=T.map(M=>{const Z=[];for(const [z,L] of M){if(z===0||z===N)continue;L.sort((a,b)=>a[0]-b[0]);let [a,b]=L[0];for(const [p,q] of L.slice(1)){if(p<=b)b=Math.max(b,q);else{Z.push([z,a,b]);[a,b]=[p,q];}}Z.push([z,a,b]);}return Z;});
 function row(r,k){const [a,b,c,d]=r,[l,h,p,q]=k===0?[a,c,b,d]:[b,d,a,c];return G[k].map(([z,u,v])=>u<=p&&q<=v?Number(h===z)-Number(l===z):0);}
 const B=[0,1].map(k=>R.map(r=>row(r,k))),cross=[];
 for(const [x,y0,y1] of G[0])for(const [y,x0,x1] of G[1])if(y0<y&&y<y1&&x0<x&&x<x1)cross.push([x,y]);
 for(let i=0;i<G[0].length;i++)for(let j=0;j<G[1].length;j++)if(R.reduce((a,_,k)=>a+B[0][k][i]*B[1][k][j],0)!==0)throw Error("mixed derivative");
 if(G[0].length+G[1].length+cross.length+1!==R.length)throw Error("Euler");
 return [G[0].length,G[1].length,cross];}
console.log(check([[0,0,1,1],[1,0,2,1],[0,1,1,2],[1,1,2,2]])); // [1,1,[[1,1]]]
 // console.log(check(exampleRects)); // [21,20,[]]
```
