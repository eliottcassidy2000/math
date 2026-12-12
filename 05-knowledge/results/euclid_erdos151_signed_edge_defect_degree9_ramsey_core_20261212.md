# An edge-defect proof for the two-degree-nine core in Erdős #151

[Erdős–Gallai #151](https://conjectures.io/problems/erdos151-erdos-151) asks whether the maximum size \(\beta(G)=|V(G)|-\tau(G)\) of a set containing no nontrivial maximal clique is always at least the triangle-free Ramsey guarantee \(H(n)\). This note gives a short signed-edge proof excluding the mixed-degree Ramsey core when \(G\) is \(K_4\)-free and \(H(n)=10\). Together with the [existing exact locally-Wagner classification and colorings](https://erdosproblemaday.com/day/151-k10-the-core-is-locally-wagner), this yields the restricted conclusion for \(K_4\)-free graphs with \(H(n)\le10\). Other proofs of the small orders are reported, and [a broader partial result](https://open-research-index.vercel.app/r/palomar/PALOMAR-2026-11-29-000001) uses different multi-anchor reductions. The new argument below is the structural degree-nine exclusion, not a claim of priority for the restricted inequality or a resolution of #151.

## Reduce to a core with eight or nine neighbors

Take a smallest counterexample among \(K_4\)-free graphs with \(H(n)\le10\), and put \(k=H(n)\). Any free set in an induced subgraph is also free in the whole graph, since any ambient maximal clique contained there is still maximal in the subgraph. Therefore \(n=R(3,k)\). Every neighborhood is free, so \(\Delta(G)\le k-1\).

If a red/blue edge coloring of \(G\) has no monochromatic triangle, recolor every edge outside all triangles red. The red graph is then triangle-free and contains an edge of every nontrivial maximal clique. Its independent sets are free in \(G\), contradiction. Thus take a minimal subgraph \(J\) of \(G\) that arrows \((3,3)\) in edges. By [Bikov, Theorem 8.2](https://arxiv.org/pdf/1604.03716#page=19), its degrees are at least eight, and each degree-eight neighborhood is one of his seven graphs. In particular \(k\ge9\).

For a vertex \(v\) of \(G\), let \(P_v\) be its triangle-free neighborhood with isolated vertices removed, and put \(t(v)=d_G(v)-\alpha(P_v)\). This is the cost of hitting every maximal clique of the neighborhood, including isolated singletons. For an independent set \(I\) of anchors, delete \(I\) and a chosen hitting set of size \(t(v)\) for each \(v\in I\). Add \(I\) back to a free set in the remainder. This is free: an ambient maximal clique using an anchor cannot use another and its remaining vertices were hit in that anchor's neighborhood. Minimality of \(G\) thus forces
\[
 \sum_{v\in I}t(v)\ \ge\ n-|I|-R(3,k-|I|)+1
\]
for the anchor sizes one and two used here. For \(k=9\), \(R(3,9)=36\) and \(R(3,8)=28\) give \(t(v)\ge8\). A core vertex has degree eight in \(G\) and a nonempty triangular neighborhood, so \(t(v)\le7\), a contradiction.

For \(k=10\) use [\(40\le R(3,10)\le41\)](https://arxiv.org/abs/2401.00392), \(R(3,9)=36\) and \(R(3,8)=28\). The anchor bounds give \(t(v)\ge4\), and \(t(v)+t(w)\ge11\) when \(v,w\) are nonadjacent. The exceptional set \(X=\{v:t(v)\le5\}\) is a clique of size at most three. A degree-nine vertex of \(J\) has all its ambient neighbors in \(J\), and none of those is isolated in its core link (every edge of a minimal Ramsey graph lies in a triangle). Its triangle-free nine-vertex link has independence at least four, so it belongs to \(X\). The number of degree-nine vertices is even by the degree sum: either zero or two.

## Use edge defects, not just the total number of triangles

For an edge \(e\) of \(J\), let \(c(e)\) count its core triangles and put \(\delta(e)=c(e)-3\). [Seymour's critical hypergraph inequality](https://erdosproblemaday.com/day/151-k10-the-core-is-locally-wagner) gives \(T\ge E\), with \(T,E\) the triangle and edge counts of \(J\): its triangle hypergraph, with graph edges as vertices, becomes 2-colorable on deleting any vertex. Thus
\[
 \sum_{e}\delta(e)=3(T-E)\quad\text{is a nonnegative multiple of three.}
\]
The seven degree-eight links have the following common properties (from Bikov's Figure 13, with a graph6 check below): link degrees are 2, 3, 4; the number of degrees 2 is even; if there are any degrees 4 there are exactly two, and those two vertices are nonadjacent in the link. A positive edge \(uv\), meaning \(c(uv)\ge4\), has both endpoints in \(X\): its common neighbors are independent in \(G\) by \(K_4\)-freeness and are nonisolated in the corresponding ambient links, so \(t(u),t(v)\le9-4=5\).

If every core vertex has degree eight, any positive-edge graph is 2-regular on at most three vertices, hence a triangle if nonempty. But the two positive neighbors of a degree-eight vertex are nonadjacent in its link. Therefore all defects are nonpositive, whence all are zero. The only cubic graph among the seven links is the Wagner graph \(M_8\). The cited locally-Wagner classification gives the Paley graph on 17 vertices and the 21-vertex Fano flag graph; neither arrows. Independent explicit color certificates for both are replayed below.

Now suppose \(x,y\) are the two degree-nine vertices. They are adjacent in the exceptional clique in \(G\), hence in \(J\) too since all ambient edges at either are used. If a degree-eight vertex had positive edges, it would have exactly two positive neighbors, necessarily \(x,y\), and those are adjacent in its link, an impossibility. So **only \(xy\) can have a positive defect**. It must have one: otherwise all defects vanish, making the sum of link degrees at \(x\) equal to \(3\cdot9\), odd. Also \(c(xy)\le5\): more common neighbors would form an independent set of size six in \(P_x\) and contradict \(t(x)\ge4\).

Every negative edge now has defect \(-1\) (it meets a degree-eight vertex, and the degree-eight links have minimum degree two). The total positive charge is at most two. The defect sum being a nonnegative multiple of three, the negative edges must cancel it exactly. At every degree-eight vertex the number of negative edges is even. One negative edge is impossible since it would have to be \(xy\), already positive. With two negative edges the only possible negative graph is \(x-z-y\) for one degree-eight vertex \(z\). Consequently \(c(xy)=5\), \(c(xz)=c(yz)=2\), and all other edge co-degrees are three.

Look now at the link of \(x\). The five neighbors of \(y\) in that link are independent by triangle-freeness. They include \(z\) of degree two and four vertices of degree three. Their edges other than those to \(y\) use \(1+4\cdot2=9\) incidences in the three link vertices not adjacent to \(y\). Each of those has degree three, so the nine incidences use their entire degree budget: they have no mutual edges. The link is bipartite. Any coloring of \(J-x\) can now extend over \(x\) by coloring the spokes red on one side and blue on the other. No triangle through \(x\) is monochromatic; this contradicts minimality of the arrowing core.

The sign is essential: the total \(T-E\) alone admits near-regular candidates, while the two units of negative edge charge must sit on a specific length-two path and force a bipartite link. This leaves \(K_4\)-free cases with larger \(H\) and the unrestricted conjecture open.

## Replay

Check the properties of the seven graph6 links, and the two literal colorings of the known connected locally-Wagner graphs. The classification itself is the cited external finite result, not performed in this replay.

```js

function decode(s){
 const n=s.charCodeAt(0)-63,b=[...s.slice(1)].flatMap(x=>Array.from({length:6},(_,i)=>((x.charCodeAt(0)-63)>>(5-i))&1));
 const a=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=1,k=0;i<n;i++)for(let j=0;j<i;j++,k++)a[j][i]=a[i][j]=b[k];return a;
}
const types=["G?\x60F\x60w","G?bF\x60w","G?rF\x60w","G?q\x60qg","GCQb\x60o","GCR\x60r_","GCrb\x60o"];
for(const g of types){
 const a=decode(g),d=a.map(r=>r.reduce((x,y)=>x+y)),up=d.map((x,i)=>x===4?i:-1).filter(x=>x>=0),down=d.filter(x=>x===2).length;
 if(d.some(x=>x<2||x>4)||down%2||up.length!==0&&up.length!==2||up.length===2&&a[up[0]][up[1]])throw Error("link profile");
}

function check(A,word){
 const n=A.length,ix=Array.from({length:n},()=>Array(n).fill(-1));let e=0,T=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j])ix[i][j]=ix[j][i]=e++;
 if(e!==word.length)throw Error("edges");
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
  if(A[i][j]&&A[i][k]&&A[j][k]){
   const [a,b,c]=[word[ix[i][j]],word[ix[i][k]],word[ix[j][k]]];
   if(a===b&&b===c)throw Error("monochromatic");T++;
  }
 return [e,T];
}
const A=decode("T|fLKfHWAXkoOLKsEAorDEEWKCwKQWEKk@zB");
const R=new Set(Array.from({length:16},(_,i)=>(i+1)**2%17));
const B=Array.from({length:17},(_,i)=>Array.from({length:17},(_,j)=>+R.has((i+17-j)%17)));
console.log(check(A,"010010111001101010110110101001000111100000101010001100110010111000101011001101101101"),check(B,"10101011010011000101010010101010011110101110011001011001010110101010"));
```
