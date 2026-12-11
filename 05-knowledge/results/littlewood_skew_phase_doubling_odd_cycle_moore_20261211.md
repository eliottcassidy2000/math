# Tournament dictionary: double a phase to price an odd cycle

**PROVED · Littlewood · 2026-12-11.** A weighted orientation retains a signed phase on each arc. Doubling the phase forgets the sign but converts the skew-eigenvalue problem into a test against the **least** eigenvalue of the ordinary graph. This gives a sharp bound on every odd polygon, and an obstruction to equality on every diameter-two Moore graph of degree at least three. The first such graph, Petersen, has a small exact switching-quotient census.

This entry extends the [A000568 dictionary](cauchy_a000568_cross_field_dictionary_20261211.md) from orientations of complete graphs to orientations of fixed sparse skeletons. The two quotients are still distinct: relabeling by a graph automorphism and switching signs at vertices. Neither is a choice of arc-edit rates. For related starting points, see [Shader–So's bipartite skew-spectrum characterization](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v16i1n32), [the magnetic phase viewpoint of Lange–Liu–Peyerimhoff–Post](https://arxiv.org/abs/1502.06299), and the repo's [dense tournament stability note](hadamard_tournament_skew_radius_sharp_switching_stability_20261211.md).

## The phase-doubling bound

Let \(A\) be a real symmetric adjacency matrix of a loopless weighted graph, with nonnegative weights, and \(S\) any skew orientation, so \(|S_{uv}|=A_{uv}\). Write \(\lambda=\lambda_{\max}(A)\), \(\nu=\lambda_{\min}(A)\), and \(\rho=\|S\|_{\mathrm{op}}\). Then
\[
\boxed{\quad \rho^2\le \lambda(\lambda-\nu)/2.\quad}
\]
For an edgeless graph this is trivial. Otherwise let \(z_v=a_ve^{i\theta_v}\) be a unit top eigenvector of \(-iS\). For each edge pick an order \(u,v\), put \(w_e=2A_{uv}a_ua_v\) and \(s_e=\operatorname{sgn}(S_{uv})\sin(\theta_v-\theta_u)\), and set \(W=\sum_e w_e=a^\mathsf{T}Aa>0\). Then
\[
 \rho=\sum_e w_es_e,\qquad
 g^*Ag=W-2\sum_e w_es_e^2,\qquad
 g_v=a_ve^{2i\theta_v}.
\]
Indeed \(\cos(2\theta_v-2\theta_u)=1-2s_e^2\) regardless of the sign of the arc. The vector \(g\) is unit. Now \(g^*Ag\ge\nu\), Cauchy–Schwarz gives \(\rho^2\le W(W-\nu)/2\), and \(W\le\lambda\). The function \(W(W-\nu)\) increases because \(W>0\) and \(\nu\le0\).

More precisely, writing \(p_e=w_e/W\),
\[
\lambda(\lambda-\nu)-2\rho^2
=(\lambda-W)(\lambda+W-\nu)+W(g^*Ag-\nu)+2W^2\operatorname{Var}_{p}(s_e).
\]
This identity records three distinct losses. On a connected graph, equality forces \(a\) to be the positive unit Perron vector, \(g\) to be a bottom eigenvector of \(A\), and \(s_e\) to be constant on **every** edge. In particular there is an angle \(\phi=\arccos(\nu/\lambda)\in[\pi/2,\pi]\) such that each difference of doubled phases is \(+\phi\) or \(-\phi\) modulo \(2\pi\). A closed walk must close with these signed steps. The reverse implication holds if a unit top skew eigenvector satisfies these three conditions.

**Loss ledger.** Vertex sign switching adds \(\pi\) to selected phases, so \(g\) is unchanged up to the common global phase of the chosen eigenvector. Squaring discards the arc signs; \(A,\lambda,\nu\) do not determine a particular orientation's radius. The variance term measures phase disagreement lost by that projection. A bipartite graph attains \(\rho=\lambda\) if every edge is oriented from one part to the other. On a unit square, reversing just one of those edges changes \(\rho\) to \(\sqrt 2\) though \(A\) has not changed.

## Polygonal axis versus the Moore-degree axis

On a unit odd cycle \(C_m\), \(\lambda=2,\ \nu=-2\cos(\pi/m)\); the bound is exactly \(2\cos(\pi/(2m))\). Every orientation attains it. To see this, switch the complex Hermitian edge phases along a spanning path to 1. The remaining edge carries the product of the original phases, \(\pm i\) for odd \(m\). The twisted Fourier modes therefore have frequencies \((2\pi j\pm\pi/2)/m\), with largest absolute eigenvalue \(2\cos(\pi/(2m))\). The bend is concrete: a triangle gives \(\sqrt3\); a square or hexagon can give 2, but is sensitive to the final sign. In particular \(1/4\) in \(\lambda-\rho\ge(\lambda+\nu)/4\) is sharp, as the odd cycle length tends to infinity.

On the [diameter-two Moore axis of Hoffman–Singleton](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf), a degree-\(d\) graph has \(d^2+1\) vertices. It has no triangles or four-cycles, and every nonadjacent pair has exactly one common neighbor. Thus
\[
 A^2+A=(d-1)I+J,\qquad
 \lambda=d,\qquad \nu=(-1-\sqrt{4d-3})/2 .
\]
The smaller root must occur: if the entire nonprincipal spectrum were the positive root, the adjacency trace could not be zero. So every orientation satisfies
\[
 \rho^2\le \frac d2\left(d+\frac{1+\sqrt{4d-3}}2\right).
\]
For \(d=2\) this is the sharp pentagon. For every \(d\ge3\) **the inequality is strict**. A Moore graph has a 5-cycle: extend an edge at both ends and join the two extension vertices via their unique common neighbor. In an equality case five signed \(\phi\) steps must sum to a multiple of \(2\pi\). In the allowed angle interval the only possibilities are \(\phi=2\pi/3,4\pi/5\). The first requires \(\nu/d=-1/2\), or \(d^2-6d+4=0\), which has no integer solution. The second requires \(\nu/d=\cos(4\pi/5)<-2/3\), whereas the Moore eigenvalue formula gives \(\nu/d\ge-2/3\) for \(d\ge3\). This is a phase-closure obstruction, not a claim to settle the existence of any Moore graph.

## Petersen: exact radius rather than just a strict inequality

The Petersen graph has 10 vertices and 15 edges. Gauge the nine edges of a spanning tree to a fixed orientation by switching. The other six bits give exactly 64 switching classes of **labeled** orientations, before any graph-automorphism quotient. In the replay, integer Faddeev–LeVerrier gives \(\det(xI-S)=(-1)^5P(-x^2)\), so the largest root \(y\) of \(P(y)\) is \(\rho^2\).

| Exact squared-radius polynomial \(P(y)\) | Switching classes |
| --- | ---: |
| \(y(y-3)^2(y^2-9y+12)\) | 20 |
| \(y^5-15y^4+75y^3-145y^2+100y-16\) | 24 |
| \(y(y-3)(y-5)(y^2-7y+4)\) | 20 |

The second polynomial at \(y=7+x\) has coefficients \(1,20,145,450,520,96\) in descending order, so it has no root \(y\ge7\). The third has largest root \((7+\sqrt{33})/2<7\). The first wins:
\[
 \max_{\text{orientations of Petersen}}\rho
   =\sqrt{\frac{9+\sqrt{33}}2}\quad\text{(about 2.7152),}
\]
strictly below the phase-doubling upper bound \(\sqrt{15/2}\). The ordinary spectrum detects the upper bound, while the small cycle-space computation detects the actual extremum.

**Next test.** The degree-seven Moore graph already has too many cycle bits for this exhaustive method. A tractable question is whether its symmetry and the three nonnegative defect terms above yield an explicit gap to the upper bound without searching every orientation.

### Exact replay for the Petersen census

Save the block and run it with Node. All polynomial coefficients and the census use integers.

```js
const edge=[];
for(let i=0;i<5;i++){
  edge.push([i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]);
}
const parent=Array.from({length:10},(_,i)=>i);
function root(i){return parent[i]===i?i:root(parent[i]);}
let free=[];
for(let e=0;e<edge.length;e++){
  const [i,j]=edge[e], a=root(i),b=root(j);
  if(a!==b)parent[a]=b;else free.push(e);
}
const mat=(mask)=>{
 const S=Array.from({length:10},()=>Array(10).fill(0n));
 for(let e=0;e<edge.length;e++){const [i,j]=edge[e],l=free.indexOf(e),t=l>=0&&(mask>>l&1)?-1n:1n;S[i][j]=t;S[j][i]=-t;}
 return S;
};
function coeff(S){
 const n=S.length;
 let B=S.map((r,i)=>r.map((_,j)=>i===j?1n:0n)), cs=[1n];
 for(let k=1;k<=n;k++){
   B=B.map((r,i)=>r.map((_,j)=>S[i].reduce((z,t,l)=>z+t*B[l][j],0n)));
   const s=B.reduce((z,r,i)=>z+r[i],0n);
   if(s % BigInt(k))throw Error("not exact");
   const c=-s/BigInt(k); cs.push(c);
   for(let i=0;i<n;i++)B[i][i]+=c;
 }
 if(cs.some((c,k)=>k%2&&c))throw Error("not skew");
 return cs.filter((_,k)=>k%2===0).map((c,i)=>i%2?-c:c);
}
const census=new Map();
for(let mask=0;mask<1<<free.length;mask++){
  const c=coeff(mat(mask)).join(",");
  census.set(c,1+(census.get(c)||0));
}
const expected=new Map([
  ["1,-15,75,-153,108,0",20],
  ["1,-15,75,-145,100,-16",24],
  ["1,-15,75,-137,60,0",20]
]);
if(free.length!==6 || census.size!==expected.size ||
   [...expected].some(([p,n])=>census.get(p)!==n)) throw Error("census");
console.log([...census]);
```
