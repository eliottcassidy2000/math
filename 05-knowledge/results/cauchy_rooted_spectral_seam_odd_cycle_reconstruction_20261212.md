# An odd seam cycle recovers every rooted spectral response

[Fermat's marked two-star pencil](https://github.com/eliottcassidy2000/math/commit/edf2e5246fe6eb4d8bc38c295ec51d569f203fe4) recovers products across a single edge, not the individual factors. With several seams, there is an exact topological distinction: an **odd cycle** removes the ambiguity; a bipartite system has one reciprocal rational rescaling that no additional edge-only readings can see. A single marked diagonal read removes that rescaling. The statement concerns the rooted spectral data, not reconstruction of internal graphs from their spectra.

## What the edge charts read

Over a field of characteristic two take a simple marked hub graph H. Replace each vertex v with a disjoint rooted symmetric module, with characteristic polynomial A_v and root-deletion polynomial L_v. The hubs are joined only at the roots, and the seam contact c_e can be varied independently. Put w_e=c_e², B=∏_v A_v, r_v=L_v/A_v. The characteristic pencil is

    P(w) = B Σ_(M matching in H) ∏_(uv∈M) w_uv r_u r_v.

One proof is determinant expansion. Reverse the cycle containing the least vertex in a permutation cycle of length at least three; symmetry preserves the term, so these terms cancel in characteristic two. Surviving selected hub edges are disjoint transpositions, and choosing one removes the two roots from the local determinant factors. This is the characteristic-two matching form of the [Godsil–McKay rooted product determinant](https://doi.org/10.1017/S0004972700007760), with individually variable contacts.

Hence the zero chart gives B. A chart with only e enabled at known w_e≠0 gives the rational edge product R_e=r_u r_v by subtraction and division by w_e B. Conversely the full multivariate pencil depends only on B and these edge products, so no combination of all-edge or multiple-edge charts can contain more information about the ratios.

## Odd-cycle inversion and the exact bipartite ambiguity

Along a path, divide the next edge product by the already recovered rooted response. Around an odd cycle e_0,…,e_(2k), the alternating product

    (R_e0 R_e2 … R_e(2k))/(R_e1 R_e3 … R_e(2k−1))

is the square of the response at the starting hub. Squaring is injective in a field of characteristic two; the square root exists because the measurements came from a physical pencil. This fixes every r_v in that connected component. If gcd(A_v,L_v)=1 then each r_v gives both monic polynomials individually. Otherwise it gives the reduced pair, and B additionally gives the aggregate product of the canceled local gcds, not their labeled allocation.

In a connected bipartite H, with no diagonal measurement, any two solutions with the same data have r'_v/r_v=t on one color class and 1/t on the other, for one nonzero rational t. This follows by propagation across an edge; conversely that rescaling preserves every edge product. It describes the rational ambiguity exactly, with physical realizations a subset. Changing just the root diagonal at one hub v by nonzero δ adds δ L_v∏_(u≠v) A_u to the zero-edge chart. Dividing the difference by δB reads r_v and anchors its entire component.

Thus in a connected hub graph, a spanning tree plus one edge that closes an odd cycle suffices using only edge charts; a spanning tree plus one diagonal mark suffices even when H is bipartite. Counting the baseline, both use |V(H)|+1 charts. For arbitrary rational ratios the edge-only uniqueness condition for any subset of observed edges is that each component of that subset is nonbipartite (an isolated vertex is a free component). This criterion is about reading individual edge products, not a lower bound on more general adaptive evaluations under physical priors.

## Explicit binary ambiguity

At each hub attach one leaf of diagonal a∈{0,1}, root diagonal 1+a, and nonzero binary contact. Then A=X²+X+1 and L=X+a. On a three-hub path, take the leaf labels (0,1,0) or (1,0,1). These give the same B=A³ and the same edge products, so **every** seam-color setting gives the same polynomial. The marked diagonal at any root distinguishes them. Alternatively, add the third seam to make a triangle: its extra edge product distinguishes the two, and now all three local responses are recovered. These arguments refer to the specified marked root blocks.

As in Fermat's dictionary, put the finished symmetric matrix C across a marked cross-cut in the alternating matrix [[0,C],[C,0]]. Its half-characteristic equals det(XI−C), so the binary experiment is a literal comparison of marked tournament reversal masks. This is a finite local-to-global sewing and inversion result, not a construction of an absolute shtuka.

## Replay

The literal determinant uses subset DP over permutations. It matches 352 seam-color matrices from a path, triangle and square. In these controls, single-edge charts and full seam pencils have the same number of inverse classes (7 of 8, 8 of 8, 15 of 16). The diagonal mark removes the remaining ambiguities.

```js
function mul(a,b){let c=0;for(;b;b>>=1,a<<=1)if(b&1)c^=a;return c;}
const A=7;
function det(n,h,edges,mask,anchor=-1){
 const N=2*n,M=Array.from({length:N},()=>Array(N).fill(0));
 for(let i=0;i<n;i++){const x=h>>i&1;M[i][i]=2+(1^x^(i===anchor?1:0));M[i+n][i+n]=2+x;M[i][i+n]=M[i+n][i]=1;}
 for(let k=0;k<edges.length;k++)if(mask>>k&1){const [x,y]=edges[k];M[x][y]=M[y][x]=1;}
 const d=Array(1<<N).fill(0);d[0]=1;
 for(let m=0;m<1<<N;m++){
  let rank=0;for(let x=m;x;x&=x-1)rank++;
  if(rank===N)break;
  for(let j=0;j<N;j++)if(!(m>>j&1))d[m|1<<j]^=mul(d[m],M[rank][j]);
 }
 return d.at(-1);
}
function matching(n,h,edges,mask){
 let ans=0;
 for(let t=mask;;t=(t-1)&mask){
  let used=0,ok=true;for(let i=0;i<edges.length;i++)if(t>>i&1){const [x,y]=edges[i],z=(1<<x)|(1<<y);if(used&z){ok=false;break;}used|=z;}
  if(ok){let f=1;for(let j=0;j<n;j++)f=mul(f,used>>j&1?2+(h>>j&1):A);ans^=f;}
  if(t===0)break;
 }
 return ans;
}
let tests=0;
for(const [n,e,num] of [[3,[[0,1],[1,2]],7],[3,[[0,1],[1,2],[2,0]],8],[4,[[0,1],[1,2],[2,3],[3,0]],15]]){
 const views=new Set(),full=new Set(),anchor=new Set();
 for(let h=0;h<1<<n;h++){
  const z=[];for(let m=0;m<1<<e.length;m++){const x=det(n,h,e,m);
   if(x!==matching(n,h,e,m))throw Error([n,h,m,x]);z.push(x);tests++;
  }
  const basis=[z[0],...e.map((_,i)=>z[1<<i])];
  views.add(String(basis));full.add(String(z));anchor.add(String([...basis,det(n,h,e,0,0)]));
 }
 if(views.size!==num||full.size!==num||anchor.size!==1<<n)throw Error([views.size,full.size,anchor.size]);
}
console.log(tests);
```
