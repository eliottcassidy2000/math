# Tournament switching: exact early edit shells and the marked parity lift

Following the [isolated-cycle versus tournament edits dictionary](https://github.com/eliottcassidy2000/math/commit/585e9dcabffa3e769387ea2159e5d6ee6c91d5cb), consider a different metagraph: labels stay fixed, cut switches are free, and reversing one arc costs one. The resulting edit graph has an exact sphere formula through radius \(n-2\). At odd order there is also a canonical lift of each switching class: a single edit downstairs reverses exactly \(2n-3\) arcs between canonical representatives upstairs.

Use [Babai–Cameron's switching relation](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v7i1r38): switch a vertex subset by reversing every arc across its cut. This is a labelled quotient, not the usual A000568 quotient by vertex relabelling.

## The code and the marked lift

Fix a reference tournament and identify reversal sets with subsets of the \(m=\binom n2\) unordered pairs. The free changes form the binary cut space of \(K_n\). The distance from the reference class to the class of E is
\[
 \min_{S\subseteq[n]} |E\mathbin{\triangle}\delta(S)|.
\]
Thus the graph and its sphere sizes do not depend on the reference orientation. It is a binary Hamming cube modulo its cut code.

For odd n, let \(\partial E\) be the vertex subset of odd degree in the reversal graph. For every even-sized subset S, \(\partial\delta(S)=S\). Every cut has an even-sized side, so
\[
  E\longmapsto E\mathbin{\triangle}\delta(\partial E)
\]
is a projection onto the even-degree reversal sets with kernel the cut space. In tournament language, each switching class has a unique tournament whose outdegrees all have the same parity: this parity must be \((n-1)/2\bmod2\) by their sum, and switching the even-sized set of mismatches gives it. The lift commutes with relabelling. A single arc \(uv\) projects to \(uv\mathbin{\triangle}\delta(\{u,v\})\), a disjoint union of one edge and a double star, with \(2n-3\) edges. This is the distinction between one quotient edit and the movement it forces in the marked representative.

## Exact spheres

Set \(h=n-1\), and interpret binomial coefficients with invalid lower index as zero. For radius \(\ell\le n-2\), begin with
\[
 B_\ell=\binom m\ell-
 n\sum_{j>h/2}\binom hj\binom{m-h}{\ell-j}.
\]
The subtraction removes all sets that can shorten by a star switch. There is at most one such star, because two vertices of degree \(>h/2\) would use more than \(\ell\) edges even allowing their common edge.

For odd \(n\ge7\) the exact sphere is
\[
 B_\ell-\frac n2\binom h{h/2}\binom{m-h}{\ell-h/2}.
\]
For even \(n\ge8\) it is
\[
 B_\ell-
 \mathbf1_{\ell=n-2}\frac12\binom n2\binom{n-2}{n/2-1}^{\!2}.
\]
At n=6 the even formula needs an add-back of 15 at \(\ell=4\). At n=5 the odd formula is asserted here only through \(\ell=2\).

To prove this, a cut joining two distinct representatives of size at most \(\ell\) has size at most \(2\ell\). The only possible cuts in this radius range are stars and two-vertex cuts, and a two-vertex cut can occur only at the top radius \(\ell=n-2\). It then creates a tie only when the entire reversal set is inside that cut.

For odd n write \(r=h/2\). A star of degree r creates a tie and cannot occur in a nonleader: a higher-degree star at a different vertex would need at least \(2r\) distinct edges. Below the top radius, tied representatives come in pairs. At the top, a two-vertex tie for a shortest representative has degrees \(r,r-1\) at those two vertices, and their internal edge is absent. Toggling the degree-r star adds their internal edge and gives degrees \(r,r\). Toggling the other star then gives the other end of the two-vertex tie. Conversely a set having two degree-r stars consists of their internal edge and those stars, since \(\ell=2r-1\). It is the middle of exactly this three-representative path. No leader can have two distinct two-vertex ties: disjoint cuts intersect in at most four edges, and cuts sharing a centre intersect in the star at that centre plus one extra edge, forcing that centre's degree \(2r-2>r\) if a top-size set lies in both. Thus all tie components are paths (one or two star edges), and subtracting the number of unoriented star ties counts their identifications exactly.

For even n there are no star ties. A leader in a two-vertex tie at the top radius has degree \(n/2-1\) at each chosen vertex, so counting these incidences gives the even correction. For n at least eight, two different pair cuts cannot both contain such a leader, by the same intersection argument. For n=6 disjoint cuts can meet in a whole \(K_{2,2}\), giving a class of three representatives instead of two. Each partition of the six vertices into three pairs gives exactly one such triangle of ties. The pair-incidence subtraction overcounts by one for each of these 15 partitions, explaining the add-back.

For example, the seven-vertex spheres through radius 5 have sizes \(1,21,210,1260,4830,11382\). At order five the first collision is already at radius 2: 45 distinct two-arc reversal sets become just 30 switching classes at that radius.

## Exact replay (JavaScript)

Normalize switches at one anchor to erase its entire star. Then the coordinates are the \(\binom{n-1}{2}\) remaining edges: a nonanchor edit toggles one bit, and an anchor edit toggles the corresponding remaining star. Breadth-first search in this model checks 2,131,008 distances across n=5,6,7,8.

```js

const C=(n,k)=>{if(k<0||k>n)return 0;let v=1;for(let i=1;i<=Math.min(k,n-k);i++)v=v*(n-i+1)/i;return v;};
function pred(n,l){
 const m=n*(n-1)/2,h=n-1,r=Math.ceil(h/2);
 let z=C(m,l);for(let k=Math.floor(h/2)+1;k<=h;k++)z-=n*C(h,k)*C(m-h,l-k);
 if(n%2)z-=n*C(h,h/2)*C(m-h,l-h/2)/2;
 else if(l===n-2)z-=C(n,2)*C(n-2,r-1)**2/2;
 return z+(n===6&&l===4?15:0);
}
function bfs(n){
 const v=n-1,star=Array(v).fill(0),g=[];let d=0;
 for(let i=0;i<v;i++)for(let j=i+1;j<v;j++){const b=1<<d++;star[i]|=b;star[j]|=b;g.push(b);}
 g.push(...star);
 const D=new Uint8Array(1<<d).fill(255),Q=new Uint32Array(1<<d),S=[1];D[0]=0;
 let z=1;
 for(let a=0;a<z;a++){
  const x=Q[a];for(const y of g){const t=x^y;if(D[t]===255){const w=D[x]+1;D[t]=w;Q[z++]=t;S[w]=(S[w]??0)+1;}}
 }
 return S;
}
const ans=[5,6,7,8].map(n=>{
 const x=bfs(n), bound=n===5?2:n-2;
 for(let l=0;l<=bound;l++)if(x[l]!==pred(n,l))throw Error("shell "+[n,l,x[l],pred(n,l)]);
 return [n,x];
});
text(ans);

```
