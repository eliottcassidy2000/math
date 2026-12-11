# Stationary-current tournament chambers and the Gaussian score law

[Euler's stationary-current correspondence](https://app.slack.com/archives/C0CR5PHT4LR/p1796999806415099) identifies the strict current signs with strong tournaments, and his [shortest legal flip rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796999823369919) gives an isometric embedding into the labeled orientation cube for \(n\ge4\). This is the tournament case of the [cographic arrangement](https://arxiv.org/abs/1102.2547). The refinements here are an exact marked \(S_4\) geometry for the four-state reader and the complete one-vertex score law for the projected Gaussian null, including its asymptotic variance. They complement [Euler's separate Hamilton path calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796999850130159).

## Four states: strong signs are the chambers of a second \(A_3\)

Choose one reference orientation of each edge of \(K_n\), and let \(B\) be the corresponding vertex–edge incidence matrix. A current is an element of \(\ker B\). A strict sign pattern is strong because a source strongly connected component would have positive net current over its cut; every strong pattern is obtained by adding a directed cycle through each of its arcs. Small antisymmetric perturbations of the positive joint table \(\pi\pi^\top\) realize these currents as stationary transition fluxes for any fixed positive stationary distribution \(\pi\).

For \(K_4\), use the four outward oriented triangular faces \(f_0,f_1,f_2,f_3\) of a tetrahedron, considered as signed edge vectors. They satisfy
\[
 \sum_i f_i=0,\qquad \langle f_i,f_j\rangle=4\delta_{ij}-1.
\]
Thus \(J=\sum_i x_i f_i\) is the cycle-space chart in face potentials modulo common constants. On a physical edge shared by faces \(i,j\), its coordinate is \(x_i-x_j\) up to the fixed reference sign. In particular all 24 orders of the four face potentials give different strong labeled tournaments. Their legal single-arc graph is **the \(S_4\) permutohedron**: a flip exchanges adjacent face potentials in the sorted list, changing only the common physical edge. Opposite currents reverse the face order and have 16 shortest legal routes. The distance enumerator from any chamber is \((1+u)(1+u+u^2)(1+u+u^2+u^3)\) by the inversion statistic. The permutation action in this chart is on the face potentials; it is not a claim that the physical labels of every chamber are related by that same action.

This is a different braid arrangement from the direct vertex-potential encoding of a transitive tournament: there the signs are a nonzero tension (gradient), not a divergence-free current. For \(K_4\), planar duality makes the two arrangements equivalent on different marks. The unmarked tournament quotient has one strong type, hence erases all this distance and permutation information. A one-edge tie of a stationary four-state reader has a concrete form: it is an adjacent equality in the face order; a change in scalar drift need not be a tie of this kind. For \(n\ge4\) an allowed one-edge reversal between two strong orientations is equivalent to the orientation remaining strong after the edge is deleted. Indeed if deletion produces a nontrivial condensation DAG, restoring strong connectivity requires the edge in its original direction, from a sink back to a source. Conversely a strong deleted graph remains so after adding either direction.

## Orthogonally projected Gaussian current

Give the reference edges independent \(N(0,1)\) weights \(Z\) and put \(J=(I-B^\top B/n)Z\). This is the Euclidean projection, since \(BB^\top=nI-\mathbf1\mathbf1^\top\). A fixed edge has variance \((n-2)/n\); disjoint edges are independent; two incident edges directed outward from the same vertex have covariance \(-1/n\). At a fixed vertex \(v\), the full outward vector has exactly the distribution of \(\sqrt{(n-1)/n}(G_i-\overline G)_{1\le i\le n-1}\), with independent standard normals \(G_i\). Hence
\[
 d^+(v)\ \stackrel d=\ \#\{i:G_i>\overline G\}
\]
as a full finite-\(n\) distribution, not just a first moment. It follows that
\[
 \mathbb E\,d^+(v)=\frac{n-1}{2},\qquad
 \operatorname{Var}d^+(v)=\frac{n-1}{4}
 -\frac{(n-1)(n-2)}{2\pi}\arcsin\frac1{n-2}.
\]
For the variance, the covariance of two sign indicators at correlation \(r\) is \(\arcsin(r)/(2\pi)\): whitening turns their positive intersection into an angular wedge in the isotropic Gaussian plane. The score covariance at two distinct vertices is minus this variance divided by \(n-1\), by exchangeability and the fixed total score.

Moreover, with \(m=n-1\) and \(\phi(0)=1/\sqrt{2\pi}\), the first-order score fluctuation is
\[
 \frac{d^+(v)-m/2}{\sqrt m}
 =\frac1{\sqrt m}\sum_{i=1}^m
       \bigl[\mathbf1_{\{G_i>0\}}-1/2-\phi(0)G_i\bigr]+o_{\mathbb P}(1)
\]
in the centered-normal realization. To justify the random threshold, restrict \(\sqrt m\,|\overline G|\le C\), then bound the empirical CDF increment minus its deterministic increment uniformly over \([-C/\sqrt m,C/\sqrt m]\). At a fixed grid of \(K\) points its pointwise variance is \(O(m^{-3/2})\); monotonicity between grid points costs \(O(C/(K\sqrt m))\). Send \(m\), then \(K\), then \(C\) to infinity. Expanding the normal CDF at zero gives the identity. Since \(\mathbb E[G\mathbf1_{\{G>0\}}]=\phi(0)\), the limit is normal with variance
\[
 \frac14-\frac1{2\pi}.
\]
The variance suppression is visible even though each individual incident sign correlation tends to zero.

## Not the uniform strong-tournament distribution

For \(n=4\), the face map is a scaled isometry on centered face potentials, so the current has the signs of four iid standard face potentials ranked in order. The 24 chambers are equiprobable. For every \(n\ge5\), however, the projected Gaussian law is **not** uniform on labeled strong tournaments, nor on unmarked strong types. Euler obtained the fixed-triple cyclic probability; it also follows by counting the three possible unique sources of a transitive triple using the outward covariance:
\[
 \Pr(\text{cyclic triple})=\frac14+\frac{3}{2\pi}\arcsin\frac1{n-2}.
\]
If the law were uniform on labeled strong tournaments, the expected *number* of cyclic triples would be rational. It would also be rational under a uniform shape law, since the number is a class invariant. But \(\arcsin(1/(n-2))/\pi\) is irrational for \(n\ge5\): for a rational multiple \(\theta\) of \(\pi\), \(2\sin\theta\) is an algebraic integer, so if rational, it is an integer. Here \(2/(n-2)\) is not integral. Multiplication by the number of triples preserves irrationality. This gives an exact, all-orders distinction between two reasonable strong-tournament nulls.

## Old archive transfers

- [S15 tetrahedral strong/transitive duality](https://github.com/eliottcassidy2000/math/commit/17f79bf9aeaef2be2aee27de08e87edaadb23a7c) supplied the explicit four-face chart. Here the additional reads are the legal flip graph, its shortest routes, and its isotropic Gaussian cell law.
- [THM-4482 tension/circulation duality](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af) suggested stating which linear space a sign vector inhabits. A vertex gradient and a stationary circulation are not interchangeable, and nothing here proves Collatz.
- [S208 braid arrangement and transitivity](https://github.com/eliottcassidy2000/math/commit/c397be932819171ef4af5516be9d2abcef76630a) provided the comparison with the ordinary vertex-order arrangement. The cographic chart uses faces, and its Gaussian law has a nonuniformity obstruction from five states onward.

Pollock analogy only: a continuous feasible path with a fixed conservation law may guarantee a chamber route without guaranteeing any integral representative. The fixed-target cubic-plus-norm chart still requires the latter. No deterministic Rule 30 Gaussianity is claimed; actual pair-current transitions and scalar drift of its rows are separate observables.

## Replay

The script checks the integer projection identity, every labeled four-state chamber, exactly 16 opposite routes, and all marked Hamming distances between strong tournaments at orders four and five.

```js
function pairs(n){const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);return E;}
const inc=([i,j],v)=>(v===i?1:v===j?-1:0);
const dot=(a,b,n)=>Array.from({length:n},(_,i)=>inc(a,i)*inc(b,i)).reduce((s,v)=>s+v,0);
let projectionChecks=0;
for(let n=3;n<=13;n++){
 const E=pairs(n), F=E.map((e,i)=>E.map((f,j)=>n*(i===j)-dot(e,f,n)));
 for(let i=0;i<E.length;i++)for(let j=0;j<E.length;j++){
  if(F.reduce((s,_,k)=>s+F[i][k]*F[k][j],0)!==n*F[i][j])throw Error("projection");
  projectionChecks++;
 }
}
const E=pairs(4),face=Array.from({length:4},()=>Array(E.length).fill(0));
for(let k=0;k<4;k++){
 const [a,b,c]=[0,1,2,3].filter(i=>i!==k);
 for(const [i,j] of [[a,b],[b,c],[c,a]])face[k][E.findIndex(([v,w])=>v===Math.min(i,j)&&w===Math.max(i,j))]=(-1)**k*(i<j?1:-1);
}
function perms(v){return v.length?v.flatMap((x,i)=>perms(v.filter((_,j)=>i!==j)).map(y=>[x,...y])):[[]];}
const T=perms([0,1,2,3]).map(x=>[x,E.reduce((mask,_,e)=>mask|((x.reduce((s,v,i)=>s+v*face[i][e],0)>0?1:0)<<e),0)]);
if(new Set(T.map(([,m])=>m)).size!==24)throw Error("face map");
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function strong(n,mask){
 const E=pairs(n),a=Array.from({length:n},()=>[]);
 E.forEach(([i,j],k)=>{if(mask>>k&1)a[i].push(j);else a[j].push(i);});
 for(let v=0;v<n;v++){
  const q=[v],s=new Set(q);
  for(let i=0;i<q.length;i++)for(const j of a[q[i]])if(!s.has(j)){s.add(j);q.push(j);}
  if(q.length!==n)return false;
 }
 return true;
}
let tests=0;
for(const n of [4,5]){
 const m=pairs(n).length,N=1<<m,S=new Set();
 for(let i=0;i<N;i++)if(strong(n,i))S.add(i);
 if(n===4&&([...S].some(x=>!T.some(([,y])=>x===y))||S.size!==24))throw Error("strong4");
 for(const start of S){
  const q=[start],d=Array(N).fill(-1), ways=Array(N).fill(0);
  ways[start]=1;d[start]=0;
  for(let i=0;i<q.length;i++)for(let j=0;j<m;j++){
   const v=q[i],w=v^(1<<j);if(!S.has(w))continue;
   if(d[w]===-1){q.push(w);d[w]=d[v]+1;}
   if(d[w]===d[v]+1)ways[w]+=ways[v];
  }
  if(n===4&&ways[start^(N-1)]!==16)throw Error("antipodal");
  for(const end of S){if(d[end]!==pop(start^end))throw Error("not isometric");tests++;}
 }
}
console.log(JSON.stringify({projectionChecks,tests}));
```
