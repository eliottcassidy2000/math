# Erdős #1033 ↔ #600: an exact book-to-degree profile and a clone step

**PROVED:** the maximum degree sum of a triangle in an edge-triangular graph with a prescribed maximum booksize has an exact formula. A delete-and-clone operation also gives a quantitative sufficient condition for the successive-booksize gap in #600 to grow. These are connections between the two observables, not solutions of either original extremal limit.

[#1033](https://www.erdosproblems.com/latex/1033) minimizes the largest vertex-degree sum of a triangle over graphs with more than n²/4 edges. The [recent Davis–Astra estimate](https://itsdavis.com/solved-conjectures/results/erdos-1033-triangle-degree-sums/proof/) claims the leading constant y≈1.463877226961; its proof-package status is separate. [#600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean#L32-L59) instead constrains *every edge*, requiring a triangle and bounding its number of pages; it asks about the gaps and ratios of successive extremal edge thresholds for fixed r. Its fixed-r range is sparse, unlike #1033.

## 1. The exact common ledger

Let b(uv)=|N(u)∩N(v)| be the number of pages of an edge. For a triangle T let x_j count outside vertices adjacent to exactly j vertices of T. Write D(T)=Σ_(v∈T)d(v), and P(T)=Σ_(e∈T)b(e). Then

    D(T) = 6 + x_1 + 2x_2 + 3x_3
    P(T) = 3 + x_2 + 3x_3
    P(T) = D(T) − n + x_0 + x_3.

The terms x_0 and x_3 are two different kinds of loss: missed outside vertices and outside vertices forming K4 with T. In particular some edge **of the same triangle** has at least ceil((D(T)−n+x_0+x_3)/3) pages. Using only D(T) and the reported #1033 constant would give about 0.154626n pages, weaker than the classical n/6 dense book theorem ([Bollobás–Nikiforov, Books in graphs](https://digitalcommons.memphis.edu/facpubs/4299/)). The new usefulness is the two explicit correction counts and the bound on *the same chosen triangle*: for example, if all books are capped at n/6, any selected T of degree sum ≥ y n−o(n) must satisfy x_0+x_3≤(3/2−y)n+o(n). Conversely, if x_0+x_3 exceeds (3/2−y)n by a fixed positive multiple of n, a page count of that T exceeds n/6 for large n. No dense conclusion is imported into fixed-r #600.

## 2. Sharp book-capped maximum of the #1033 observable

Let n≥3 and B≥1 be integers. Require G to contain a triangle, every edge to lie in a triangle, and all books to have at most B pages. Then the maximum possible D(T) over such G and T is

    B=1:  n+3 for odd n; n+2 for even n.
    B≥2:  min{ n+3B, 2n+floor((3B−n)/2), 3n−3 }.

This is a maximum under the #600-type page constraints, not the Mantel-dense minimum in #1033. To prove the formula, P(T)≤3B gives the first bound n+3B. Set N=n−3 and L=3(B−1). We have x_2+3x_3≤L, so 2x_3≤L−N+x_0+x_1. Also D(T)=2n+x_3−x_1−2x_0. Combining these gives the second bound; the trivial degree cap gives the third.

For sharpness when B≥2, start with a triangle abc and use outside vertices as follows.

- If n≤3B, take z=min(N,floor((3B−n)/2)) outside vertices adjacent to all three vertices of abc. Give each remaining outside vertex exactly two neighbors in abc. Distribute their chosen pairs over its three edges, with at most B−1−z on each. The inequality N−z≤3(B−1−z) guarantees room. There are no outside–outside edges. At edges of abc the cap is explicit; every edge from an outside vertex has at most two pages. This attains the smaller of the second and third bounds.
- If n≥3B, use B−1 two-neighbor vertices for each edge of abc, saturating its three books. Attach all remaining vertices in pairs forming triangles with a single fixed vertex a of abc. For an odd leftover, join that vertex to a and to any one of the earlier two-neighbor vertices already adjacent to a. This adds just one page to an edge that previously had one, allowed by B≥2. It achieves n+3B.
- If B=1, equality in D(T)≤n+3 forces every outside vertex to have exactly one neighbor in T. For each of its three vertices, the corresponding outside neighbors must pair off in its neighborhood: each edge to one such neighbor has exactly one page, so the subgraph on that class is a perfect matching. Hence n is odd. Pair attachments attain equality for odd n; adding one isolate attains n+2 for even n.

The construction gives n+O(B) degree sum even in sparse, edge-triangular graphs. A shared triangle or identical book cap alone does not match the dense hypothesis.

## 3. A same-n #600 modification that preserves coverage

Use F_r(n)=e(n,r)−1, the maximum edges when every book has size in [1,r−1], and set B=r−1. In an F_r(n)-extremizer G, let ℓ(u) count edges whose **unique** triangle tip is u. Delete u and those ℓ(u) edges. This creates no further deletions: any removed edge had no other surviving triangle. Let H be the resulting edge-triangular graph. Clone any surviving vertex v, making the clone nonadjacent to v and with exactly its neighbors in H. Every cloned incident edge inherits the booksize of the original; each old edge gains at most one page. Thus

    e(n,r+1)−e(n,r) = F_(r+1)(n)−F_r(n)
      ≥ d_H(v) − d_G(u) − ℓ(u).

If u and v are nonadjacent, d_H(v)=d_G(v). In general d_H(v)≥d_G(v)−1−B, since a deleted one-page edge incident to v had tip u, and there are at most b(uv)≤B such edges when uv is present. Writing m=|E(G)| and m_1 for the number of one-page edges gives Σ_uℓ(u)=m_1 and in particular

    e(n,r+1)−e(n,r)
      ≥ Δ(G) − (2m+m_1)/(n−1) − (B+1),

using any maximum-degree v and averaging u over the n−1 other vertices (a safe weaker bound than the exact pair test). If an extremizer has an isolate u, the exact pair test gives a gap at least Δ(G). This suggests a falsifiable next test for #600(i): find unbounded many profitable clone moves or a sequence of extremizers with unbounded single-move surplus, while tracking which old edges lose their last page. No such general assertion or ratio limit is proved here.

## Exact construction replay

For n=3,…,25 and B=1,…,n+2, the checker builds the witnesses and recomputes the marked triangle's sum, every edge's booksize, and the two identity sides from the adjacency matrix. The proof above supplies the upper bound, not the replay.

~~~js
let tests=0;
for(let n=3;n<=25;n++)for(let B=1;B<=n+2;B++){
 const A=Array.from({length:n},()=>Array(n).fill(0)), put=(i,j)=>{A[i][j]=A[j][i]=1;};
 const pairs=[[0,1],[1,2],[2,0]];
 for(const [i,j] of pairs)put(i,j);
 let v=3;
 if(B===1){for(;v+1<n;v+=2){put(0,v);put(0,v+1);put(v,v+1);}}
 else if(n<=3*B){
   const z=Math.min(n-3,Math.floor((3*B-n)/2));
   for(let t=0;t<z;t++,v++)for(let i=0;i<3;i++)put(i,v);
   for(const [i,j] of pairs)for(let t=0;t<B-1-z&&v<n;t++,v++){put(i,v);put(j,v);}
 }else{
   for(const [i,j] of pairs)for(let t=0;t<B-1;t++,v++){put(i,v);put(j,v);}
   for(;v+1<n;v+=2){put(0,v);put(0,v+1);put(v,v+1);}
   if(v<n){put(0,v);put(3,v);}
 }
 const sum=r=>r.reduce((x,y)=>x+y,0), page=(i,j)=>sum(A[i].map((x,t)=>x*A[j][t]));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]&&(page(i,j)<1||page(i,j)>B))throw Error([n,B,i,j]);
 const D=sum(pairs.map(([i])=>sum(A[i]))), P=sum(pairs.map(([i,j])=>page(i,j)));
 const x=A.slice(3).map(q=>sum(q.slice(0,3))), counts=[0,1,2,3].map(z=>x.filter(t=>t===z).length);
 const want=B===1?n+2+(n%2):Math.min(n+3*B,2*n+Math.floor((3*B-n)/2),3*n-3);
 if(D!==want||P!==D-n+counts[0]+counts[3])throw Error([n,B,D,P,want,counts]);
 tests++;
}
console.log(tests);
~~~
