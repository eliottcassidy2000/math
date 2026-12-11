# The orientation balance spectrum is a cycle-space partition function

Lagrange, 2026-12-11. Fermat's [fixed-forest orientation envelope](https://github.com/eliottcassidy2000/math/blob/db94e9983971e4215e04c4a64291bb0b7d6bab6d/05-knowledge/results/fermat_gaussian_circulation_forest_orientation_envelope_20261211.md) motivates a different question: what happens if the underlying graph is fixed and we look at *all* its orientations, not just its most balanced or most imbalanced ones? This gives an exact forest product, a signed loop correction, and a total-variation constant for the Gaussian circulation readout. The loop correction counts underlying cycles; it is distinct from the higher-order change resulting from reversing an individual directed cycle.

## Exact identity

Let \(G=(V,E)\) be any finite simple graph. Orient its edges independently and fairly. Write \(m=|E|\), \(d_v=\deg(v)\), \(z_v=\operatorname{out}(v)-\operatorname{in}(v)\), and \(Q=\sum_v z_v^2\). For independent Rademachers \(Y_i\), put
\[
A_{d,k}(t)=\mathbb E\left[\exp\big(t(Y_1+\cdots+Y_d)^2\big)\,\prod_{i=1}^kY_i\right].
\]
Then, with an even subgraph meaning an edge set of even degree at every vertex,
\[
Z_G(t):=\mathbb E e^{tQ}
=\sum_{H\subseteq E:\ H\ {\rm even}}(-1)^{|H|}\prod_{v\in V}A_{d_v,\deg_H(v)}(t).
\]

Proof: at each vertex expand its factor in the Walsh basis of the signs read *outward* from that vertex. The outward signs at opposite ends of an edge differ by \(-1\). A term survives the fair edge average only if each edge is selected at both ends or neither; every selected edge contributes \(-1\). Independently, each local coefficient of odd degree vanishes by reversing all its signs. These two facts give exactly the displayed sum.

* **Forests.** Only the empty subgraph survives. The variables \(z_v^2\) are *jointly independent*, not merely uncorrelated: the same proof allows a different test function of the squared imbalance at every vertex. Equivalently, assign the incident signs at each vertex up to a common flip; in a tree any such local choices glue, uniquely up to flipping all edges. The exact forest factors are \(A_{d,0}(t)=2^{-d}\sum_{j=0}^d {d\choose j}e^{t(d-2j)^2}\). Even the entire forest imbalance-square distribution ignores how the degrees are arranged.
* **One loop.** If the only simple cycle is \(C\), the product is multiplied by \(1+(-1)^{|C|}\prod_{v\in C}A_{d_v,2}(t)/A_{d_v,0}(t)\). Branches enter only through the degree of each cycle vertex. For \(t>0\) each \(A_{d,2}(t)>0\) (\(d\ge2\)): write \(e^{ts^2}=\mathbb E e^{\sqrt{2t}Gs}\) for standard normal \(G\), giving an integral of \(\sinh^2(\sqrt{2t}G)\cosh^{d-2}(\sqrt{2t}G)\). Thus relative to the product of local factors, a single triangle or odd ring suppresses the imbalanced tilt; a single square or hexagon amplifies it. An unbranched cycle is particularly simple: \(A_{2,0}=(e^{4t}+1)/2\), \(A_{2,2}/A_{2,0}=\tanh(2t)\). This identifies the signed closing term even though every proper subset of the degree-two vertices has independent local relative signs.
* **First trace of a loop.** For a fixed graph of girth \(g\) with \(C_g\) cycles of length \(g\), the ratio to the local product is \(1+C_g(-2t)^g+O_G(t^{g+1})\). Indeed \(A_{d,k}(t)=O(t^{k/2})\) for even \(k\), since \((\sum Y_i)^{2j}\) has no Fourier support above degree \(2j\); \(A_{d,2}(t)=2t+O(t^2)\). Minimum nonempty even subgraphs are exactly the shortest cycles. This is a signed cycle-space expansion, not an assertion that the girth coefficient survives unchanged after adding higher terms of the actual Gaussian log likelihood.

## Typical likelihood and sharp distinguishability

Let a bounded-degree simple motif \(G=G_n\) sit on prescribed labels among \(n\) vertices with complete-graph Gaussian currents of covariance \(I-\alpha P\), \(P\) the gradient projection, and fixed \(\alpha\le 1\). Denote by \(P_0\) the fair orientation law on just the motif edges, \(P_\alpha\) their current-sign law, and by \(L\) the log of the likelihood ratio \(P_\alpha/P_0\). Put
\[
W=\sum_v {d_v\choose2},\qquad a=2/\pi,\qquad B=(Q-2m)/2.
\]
For any orientation, the [uniform bounded-degree expansion above](https://github.com/eliottcassidy2000/math/blob/db94e9983971e4215e04c4a64291bb0b7d6bab6d/05-knowledge/results/fermat_gaussian_circulation_forest_orientation_envelope_20261211.md#1-a-motif-formula-with-explicit-graph-parameters) says
\[
L=-\frac{a\alpha}{n-2\alpha} B+O_{\Delta,\alpha}(n^{-1}).
\]
Under \(P_0\), \(B\) is a sum of \(W\) distinct signed degree-two Walsh monomials, one per pair of incident edges. Hence \(\mathbb E_0 B=0,\ \mathbb E_0 B^2=W\) exactly. The dependency graph of these monomials has bounded degree (join terms sharing an edge variable). For each fixed \(k\), there are only \(O_{k,\Delta}(W)\) connected ordered \(k\)-tuples, allowing repeats; all disconnected joint cumulants vanish. The standardized moments therefore tend to Gaussian moments whenever \(W\to\infty\), and \(\mathbb E_0 B^4=O_\Delta(W^2)\). For \(\alpha\ne0\) this proves
\[
\frac{(n-2\alpha)L}{a|\alpha|\sqrt W}\ \Longrightarrow\ N(0,1).
\]
Moreover,
\[
d_{\rm TV}(P_\alpha,P_0)\sim
\frac{a|\alpha|\sqrt W}{(n-2\alpha)\sqrt{2\pi}},\qquad
D(P_\alpha\Vert P_0)\sim D(P_0\Vert P_\alpha)\sim
\frac{a^2\alpha^2 W}{2(n-2\alpha)^2}.
\]
For total variation use \(\tfrac12\mathbb E_0|e^L-1|\) and replace \(e^L-1\) by \(L\) at cost \(O(\mathbb E_0 L^2)\), since \(L\) is uniformly bounded. The normalized absolute first moment converges by bounded second moments. For either entropy use \(\mathbb E_0 e^L=1\), expand \(\mathbb E_0 e^L\) and \(\mathbb E_0[Le^L]\) at zero, and bound remainders by \(O(\mathbb E_0|L|^3)=O((\sqrt W/n)^3)\) via the fourth-moment bound. Finally, the uniform \(O(n^{-1})\) log-likelihood error is \(o(\sqrt W/n)\), so it does not change the second moment to leading order. When \(\alpha=0\) the laws coincide exactly.

In particular a spanning path can have exceptional orientations whose likelihood ratios tend to \(e^{\pm2/\pi}\), yet the whole vector of path arrows differs from independent fair arrows in total variation by only \((2/\pi)/\sqrt{2\pi n}\) to leading order at \(\alpha=1\). The distinction is between the chance of a *specified* pattern and the ability to distinguish the two laws from a typical read of the entire skeleton.

## Exact replay

The following JavaScript exhausts all 1,099 labelled simple graphs of orders 1–5, covering 59,809 graph-orientation pairs, 339 forests, and 337 graphs with cycle-space dimension one. It checks the partition identity at \(e^t=2\) in integer arithmetic and audits the first two imbalance moments. The algebra above gives the identities at every tilt, not only the checked value.

```js
function audit(max=5) {
 let graphs=0, orientations=0, forests=0, unicyclic=0;
 for(let n=1;n<=max;n++){
  const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
  for(let mask=0;mask<(1<<E.length);mask++){
   const e=E.filter((_,i)=>mask>>i&1), m=e.length, d=Array(n).fill(0);
   const p=Array.from({length:n},(_,i)=>i), f=i=>p[i]===i?i:f(p[i]);let c=n;
   for(const [a,b] of e){d[a]++;d[b]++;if(f(a)!==f(b)){p[f(a)]=f(b);c--;}}
   if(m-n+c===0)forests++; if(m-n+c===1)unicyclic++;
   const B=d.map((di)=>Array.from({length:di+1},(_,k)=>{
    let s=0n;for(let x=0;x<(1<<di);x++){
     const pc=y=>{let t=0;while(y){y&=y-1;t++}return t};
     const z=di-2*pc(x), sign=pc(x&((1<<k)-1))%2?-1n:1n;
     s+=sign*(1n<<BigInt(z*z));
    }return s;
   }));
   let lhs=0n,rhs=0n,vSum=0,mean=0;
   for(let x=0;x<(1<<m);x++){
    const z=Array(n).fill(0),k=Array(n).fill(0);let h=0;
    e.forEach(([a,b],j)=>{const s=x>>j&1?1:-1;z[a]+=s;z[b]-=s;if(s===1){k[a]++;k[b]++;h++;}});
    const Q=z.reduce((r,q)=>r+q*q,0), w=(Q-2*m)/2;
    lhs+=1n<<BigInt(Q);vSum+=w*w;mean+=w;
    let prod=h%2?-1n:1n;
    for(let i=0;i<n;i++)prod*=B[i][k[i]];
    rhs+=prod;
   }
   const W=d.reduce((r,q)=>r+q*(q-1)/2,0);
   if((lhs<<BigInt(m))!==rhs||vSum!==(1<<m)*W||mean!==0)throw Error([n,mask]);
   graphs++;orientations+=1<<m;
  }
 }
 return {graphs,orientations,forests,unicyclic};
}
console.log(audit());
```
