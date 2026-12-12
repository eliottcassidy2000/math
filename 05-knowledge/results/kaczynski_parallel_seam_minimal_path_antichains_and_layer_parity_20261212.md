# Induced-path antichains and parity-triggered parallel seams

Extend [Hadamard's all-order parallel seam example](https://github.com/eliottcassidy2000/math/blob/98305679104fad327754394af1e588664111f87e/05-knowledge/results/hadamard_parallel_seams_all_order_hidden_path_20261212.md). In its two-end attachment construction, one normalized marked coefficient differs by ab·adj(K)[u,v]², with a,b the squared end weights. Here K is the common symmetric interior matrix on the selected ports, diagonal one and allowed off-diagonal entries vanishing at the expansion origin. The two end leaves and marked u,v must be selected. This note describes exactly where the first *inclusion-minimal* differences occur, and why a larger test can go blind again.

## Exactly the induced paths, with a sharp extremal count

The inclusion-minimal active interior port sets with nonzero difference are exactly the vertex sets of **induced u–v paths**. A disconnected set has zero marked cofactor. Any connected set contains an induced u–v path on a smaller or equal set (take a shortest path). On that smaller set the induced path has a unique route, and its cofactor is the nonzero product of the path entries. Conversely every strict subset of the induced path disconnects the endpoints. This argument applies even when all interior edges have the same binary-derived weight: larger sets may cancel, but the inclusion-minimal tests cannot.

With n unmarked interior ports, the maximum number of these minimal tests is the integer-break product
```
max { product d_i : d_i positive integers with sum d_i=n },
```
with empty product one. For the upper bound, if the endpoints are adjacent there is just the one induced path. Otherwise condition on the first step from u, with d available neighbors. Once a neighbor is chosen, the other d−1 neighbors cannot occur later in an induced path since they would create a chord back to u. After removing u, choosing the new endpoint and discarding its alternatives leaves at most n−d free interior vertices. This gives the recursion d·F(n−d), proving the product bound. For equality use consecutive layers of sizes d_i, endpoints singleton, complete bipartite links between neighboring layers, and no other edges. Every choice of one vertex from each layer is an induced path. The product is attained by threes and, when needed, a two or a four. Thus a single hidden marked cofactor can produce exponentially many minimal seam tests.

If each edge has an independent indeterminate, there is no cancellation on larger connected sets either: the cofactor expands as the sum over simple u–v paths of their edge products times the principal determinant off the path. Characteristic two leaves only involutions in that off-path determinant. Consequently the odd edge-exponent support identifies the path itself and no term from another path cancels it. The lowest degree records the ordinary shortest path length exactly. With shared colors it instead records parity, as the next computation shows.

## Complete layers give an exact AND of parities

For a complete layered path with endpoints singleton, let m_i be the number of selected vertices in interior layer i, and x_i the common edge weight to the next layer. Then the cofactor is exactly
```
adj(K)[u,v] = product_i x_i · product_(interior i) (m_i mod 2).
```
Thus the difference fires iff every selected interior layer has **odd** size, assuming the edge/end weights are nonzero. Doubling the number of available routes at any layer kills the read even though connectivity remains. In particular a test may pass at every minimal selection but go blind when they are all activated together.

For a direct proof, write K=I+U B U^T where U is the layer-indicator matrix and B is the weighted adjacency of the layer path, and D=U^T U is the diagonal of layer-size parities. The determinant lemma gives det K=det(I+B D). The resolvent identity gives the marked adjugate entry as (adj(I+B D) B)[0,last]. The last B column has just its predecessor, and the cofactor in the tridiagonal I+B D from layer zero to that predecessor follows the unique directed path, giving the product of the interior parities and all edge weights. These identities hold as polynomial identities, by proving them first over the rational function field. Empty selected layers give a zero parity, as expected.

## Arbitrary matrix compositions as the first mixed read

Replace the all-ones couplings between consecutive layers by arbitrary binary matrices A_i and give each layer-link a common formal variable z_i. On a chosen set of interior ports write P_i for the diagonal selection projectors. The coefficient of the product of the z_i in the unsquared marked cofactor is precisely the prescribed endpoint entry of
```
A_0 P_1 A_1 P_2 ··· P_r A_r.
```
Indeed a contributing simple path of that minimal total degree must use each consecutive link exactly once; the off-path determinant contributes only its constant one. This gives a physical seam dictionary for a marked matrix product without asserting a global arithmetic lift. With no separate variables, the same entry is the leading total-degree coefficient, and if it vanishes a higher-degree read may still see another path.

## Literal cofactor replay

Check three interior layers of all sizes zero through four, and all assignments of the four link weights in F4, by direct determinant elimination: 32,000 cofactor evaluations.

```js

const M=(a,b)=>((b&1)?a:0)^((b&2)?[0,2,3,1][a]:0), I=[0,1,3,2];
function det(A){let t=1;for(let i=0;i<A.length;i++){let r=i;while(r<A.length&&!A[r][i])r++;if(r===A.length)return 0;[A[i],A[r]]=[A[r],A[i]];let p=A[i][i];t=M(t,p);for(let j=i+1;j<A.length;j++)if(A[j][i]){let z=M(A[j][i],I[p]);for(let k=i;k<A.length;k++)A[j][k]^=M(z,A[i][k]);}}return t;}
let N=0;
for(let a=0;a<=4;a++)for(let b=0;b<=4;b++)for(let c=0;c<=4;c++)for(let w=0;w<256;w++){
  const l=[0,...Array(a).fill(1),...Array(b).fill(2),...Array(c).fill(3),4];
  const v=Array.from({length:4},(_,i)=>w>>(2*i)&3);
  const A=l.map((x,i)=>l.map((y,j)=>i===j?1:Math.abs(x-y)===1?v[Math.min(x,y)]:0));
  const got=det(A.slice(0,-1).map(x=>x.slice(1))),want=(a&b&c&1)?v.reduce(M,1):0;
  if(got!==want)throw Error([a,b,c,v,got,want]);N++;
}
console.log(N);

```
