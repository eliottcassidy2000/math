# The graphic matroid of carrier alignment, with exact spanning-tree prices

**Construction and theorem.** Fix any finite simple graph \(G=(V,E)\), with positive edge weights \(w_e\). For sufficiently small fixed \(\tau>0\), one can build low-variation signed carriers, one per vertex, with pairwise maximal aligned cosine \(\gamma_e=\tau w_e\) on edge \(e\) and zero in the limit off the graph. Moreover:

1. The graphs of jointly realizable nonvanishing edge overlaps are precisely the forests of \(G\). Every forest can attain its entire specified positive edge budget, with zero on all other edges.
2. At the central coupon crossover, for typical independently generated roots with the same fixed strong bias \(b>1/\sqrt2\) toward these carriers, the common-target probability is
\[
    m^{-\theta(b)\min_T {\bf1}^{\mathsf T}
                 (I+\tau A_T(w))^{-1}{\bf1}+o(1)} .
\]
Here \(T\) ranges over spanning forests (one tree per component) of \(G\), \(A_T(w)\) is their weighted adjacency matrix, and \(\theta(b)=(2-\sqrt{2(1-b^2)})^2/(2b^2)\). Thus a marked *set* of pairwise prices is not the gluing rule: the graphic matroid specifies which pairs can spend those prices together.

This extends [Shannon's frustrated triangle](https://github.com/eliottcassidy2000/math/blob/ec84841f06c329d864a4124b826ad15b03120360/05-knowledge/results/shannon_frustrated_carrier_triangle_joint_hit_exponent_20261212.md); the analytic inputs are [Hadamard's exact jointly attainable Gram law](https://github.com/eliottcassidy2000/math/commit/8bbb89e7ecf957a00d069b105dc021a55e7c5154) and the strong-bias supporting-line argument. This is a finite phase-gluing model, not a result on the untrimmed coupon law or absolute shtukas.

In parallel, [Shannon obtained the unweighted graphic-matroid construction and spanning-forest price](https://github.com/eliottcassidy2000/math/blob/c6b9b81d5fd72f1fd7f9740a3321c217f99151ed/05-knowledge/results/shannon_signed_carriers_realize_graphic_matroid_20261212.md). The weighted tie-breaking rule, exact K4 path–star comparison, and Hamilton-path threshold below are the additional calculations here.

## 1. Windows whose transport is consistent exactly on a forest

At vertex \(i\), put an interval of length \(\gamma_e\) for each incident edge \(e\), starting at a different marked address \(s_{i,e}\) in \((0,1/2)\). Use an identical private square-wave frequency in the two endpoint windows of \(e\), measured from their own starts. On the remaining part of each carrier use a private filler frequency. Choose all these distinct frequencies on separated polylogarithmic scales, as in the triangle: ratios between successive frequencies tend to infinity faster than any fixed first power of \(\log m\), and all are polylogarithmic. Extend antiperiodically, then sample at \(m\) sites. Distinct-frequency correlations tend to zero uniformly in alignments (integrate the higher frequency on each of the lower frequency's constancy intervals, plus a vanishing grid error). So an edge can contribute at most its window overlap length in magnitude, and can reach \(\gamma_e\) when the two windows align with matching sign.

For an oriented edge \(i\to j\), the phase compatibility equation modulo one is \(\varphi_j-\varphi_i=s_{i,e}-s_{j,e}\), with overlap possible only when its circular error is \(<\gamma_e\). Choose the starts so every simple cycle has nonzero voltage modulo one, the sum of its prescribed differences. Explicitly enumerate all \(2|E|\) half-edges by \(l=0,\ldots,2|E|-1\) and set \(s_l=2^l/2^{2|E|+2}\). Each signed cycle sum uses distinct powers of two with coefficients \(\pm1\), so is nonzero and has absolute value \(<1/2\). Take \(\tau\) so small that windows at a vertex are disjoint and for each cycle the sum of its widths is strictly smaller than the circular norm of its voltage. Now even approximate overlap around a simple cycle is impossible by the triangle inequality on the circle.

Every forest solves the phase equations exactly: propagate phases out from a root of each component. Sign lifts from period one to the signed period two can also be propagated on the tree, making every matched pair positive. For edges outside the forest whose endpoints are in the same component, another overlap would close a forbidden cycle. Edges outside the forest between different components can be kept disjoint too: after propagating, choose independent component phase origins, excluding the finitely many intercomponent relative arcs of width \(2\gamma_e\). A union bound on uniform origins gives a choice if \(\sum_e2\gamma_e<1\), which we can impose. This proves both directions of the forest statement, also for continuous phases rather than just sampled integer offsets.

## 2. Why the analytic minimizer is a spanning tree

Let \(Y=(2-\sqrt{2(1-b^2)})/b\), so \(\theta=Y^2/2\). For any jointly aligned limiting Gram matrix \(M\), the active-edge graph is a forest. Extend it to a spanning forest \(T\). Then \(M\le G_T:=I+\tau A_T(w)\) entrywise, also when some actual correlations are negative. Take \(\tau\) small enough that the maximum weighted row sum of \(\tau A_T(w)\) is strictly less than \(1/2\). The vector \(x=G_T^{-1}{\bf1}\) is positive by its Neumann-series sup-norm bound \(\|x-{\bf1}\|_\infty<1\), and \(x\le{\bf1}\) by \(x={\bf1}-\tau A_T(w)x\).

Use the nonnegative Chernoff weights \(t=Yx\) for the common carrier reads. For any carrier height vector \(y\), the carrier cost is at least \(t\cdot y-\tfrac12t^\mathsf T M t\). Each clipped residual cost \(\phi(y_i)=[(2-b y_i)_+^2/(2(1-b^2))-1]_+\) is at least \(t_i(Y-y_i)\): the supporting slope interval at \(Y\) contains \(-t_i\), since \(Y\le b\sqrt{2/(1-b^2)}\). Summing gives at least \(\theta {\bf1}^\mathsf T G_T^{-1}{\bf1}\). Conversely, for every spanning forest \(T\) the construction realizes \(G_T\) itself. Use its legal carrier height \(y=Y{\bf1}\), whose carrier cost is exactly that quadratic expression and whose residual costs vanish. The exact marked Gram law yields the displayed probability exponent.

## 3. Tie-breaking, and a four-vertex transition

At small \(\tau\), the exact tree score to minimize has expansion
\[
 {\bf1}^\mathsf T G_T^{-1}{\bf1}
   =|V|-2\tau\sum_{e\in T}w_e
        +\tau^2\sum_{i\in V}\Big(\sum_{e\ni i,\ e\in T}w_e\Big)^2
        +O(\tau^3).
\]
Since the finite set of trees is fixed, for sufficiently small \(\tau\) it first selects maximum-weight spanning forests, then breaks those ties by squared weighted degrees. For the unweighted complete graph, a path uniquely minimizes the squared degrees up to isomorphism: for any tree, \(\sum d_i^2=4|V|-6+\sum (d_i-1)(d_i-2)\), and only paths have all degrees at most two. For a complete graph on four vertices this comparison is exact throughout the small window construction, not just asymptotic:
\[
 S_{\rm path}=\frac{4-2\tau}{1+\tau-\tau^2},\qquad
 S_{\rm star}=\frac{4-6\tau}{1-3\tau^2},\qquad
 S_{\rm star}-S_{\rm path}
   =\frac{2\tau^2}{(1-3\tau^2)(1+\tau-\tau^2)}>0.
\]
All six pair maxima are identical. There are sixteen feasible spanning trees, twelve paths and four stars; the endpoint role matters in the carrier inverse even after fixing the number of feasible overlaps. This is one way a \(3+1\) vertex layout and a four-mark path can have identical pairwise inputs but different assembled cost.

### Exact assembly already encodes Hamilton paths

For connected unweighted input \(G\) on \(n\) vertices, choose the rational window width as above and also \(\tau\le1/(8n^4)\). Use rational strong-bias value \(b=7/9\), so \(Y=10/7\) and \(\theta=50/49\). Let \(S_{P_n}\) be the path score, computed by rational elimination whether or not \(G\) contains a path spanning all vertices. Deciding whether the normalized assembled price is at most \(S_{P_n}+\tau^2\) is NP-complete in the finite graph description.

Indeed, the Neumann-series terms from degree three onward are bounded in absolute value by \(n(n\tau)^3/(1-n\tau)\le\tau^2/4\), uniformly for every tree. Nonpath trees have a squared-degree excess of at least 2. Hence every such score exceeds \(S_{P_n}+\tau^2\), while a Hamilton path gives exactly \(S_{P_n}\). This is a polynomial-bit reduction from undirected Hamilton path (window addresses have \(O(|E|)\) bits); the usual reduction from undirected Hamilton cycle splits one vertex into endpoint copies and attaches a forced leaf to each. Membership in NP follows by certifying a spanning tree and evaluating its rational score. The complexity statement is about this rational window-description class, not about numerical sampling of a million-bit signed word.

## Replay

Exact integer phases verify the nonzero voltages (12 rooted loop orientations) and each of the sixteen spanning-tree alignments for \(K_4\); exact fraction elimination verifies both types' prices.

```js
// Node.js exact phase-window and Gram controls.
const check=x=>{if(!x)throw Error("replay failed")};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0){a=-a;b=-b}let d=gcd(a<0?-a:a,b);return [a/d,b/d]};
const add=([a,b],[c,d])=>Q(a*d+c*b,b*d), mul=([a,b],[c,d])=>Q(a*c,b*d);
const sub=(a,[c,d])=>add(a,[-c,d]), div=(a,[c,d])=>mul(a,[d,c]), cmp=(a,b)=>sub(a,b)[0];
const V=4, E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], M=2**(2*E.length+2);
const t=E.map((_,i)=>[2**(2*i),2**(2*i+1)]), g=Q(1,BigInt(8*M));
const mod=x=>(x%M+M)%M;
let trees=0,paths=0,stars=0,cycleTests=0;
function visit(path){
  if(path.length>=3){
   let cycle=[...path,path[0]], v=0;
   for(let i=1;i<cycle.length;i++){
    let a=cycle[i-1],b=cycle[i],e=E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
    v+=(a<b?1:-1)*(t[e][0]-t[e][1]);
   }
   check(mod(v)!==0);cycleTests++;
  }
  if(path.length<V)for(let x=0;x<V;x++)if(!path.includes(x))visit([...path,x]);
}visit([0]);
function gram(F){
 const A=Array.from({length:V},(_,i)=>Array.from({length:V+1},(_,j)=>j===i||j===V?Q(1):Q(0)));
 for(const [a,b] of F)A[a][b]=A[b][a]=g;
 for(let i=0;i<V;i++){let v=A[i][i];A[i]=A[i].map(x=>div(x,v));
  for(let j=0;j<V;j++)if(j!==i){let b=A[j][i];A[j]=A[j].map((x,k)=>sub(x,mul(b,A[i][k])));}
 }return A.reduce((s,r)=>add(s,r[V]),Q(0));
}
for(let m=0;m<2**E.length;m++){
 const F=E.filter((_,i)=>m>>i&1);if(F.length!==3)continue;
 const phase=[0],d=[0,0,0,0];for(const [a,b] of F){d[a]++;d[b]++}
 for(let j=0;j<V;j++)for(const [a,b] of F){let id=E.findIndex(([x,y])=>x===a&&y===b);
 if(phase[a]!==undefined&&phase[b]===undefined)phase[b]=mod(phase[a]+t[id][0]-t[id][1]);
 if(phase[b]!==undefined&&phase[a]===undefined)phase[a]=mod(phase[b]+t[id][1]-t[id][0]);}
 if(phase.filter(x=>x!==undefined).length!==V)continue;
 for(let i=0;i<E.length;i++){const [a,b]=E[i],on=mod(phase[a]+t[i][0]-phase[b]-t[i][1])===0;check(on===Boolean(m>>i&1));}
 const pair=gram(F),x=pow(g,2);
 if(Math.max(...d)===3){stars++;check(cmp(pair,div(sub(Q(4),mul(Q(6),g)),sub(Q(1),mul(Q(3),x))))===0n)}
 else{paths++;check(cmp(pair,div(sub(Q(4),mul(Q(2),g)),sub(add(Q(1),g),x)))===0n)}
 trees++;
}
function pow(x,n){let a=Q(1);for(let i=0;i<n;i++)a=mul(a,x);return a;}
console.log({trees,paths,stars,cycleTests});
```
