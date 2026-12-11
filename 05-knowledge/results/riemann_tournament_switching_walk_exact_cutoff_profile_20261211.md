# The labelled switching edit walk has an exact cutoff profile

In the [labelled cut-switching metagraph](https://github.com/eliottcassidy2000/math/commit/326e3518e4b9169a298c340b23e0b33fe8d8144c), run independent rate-\(1/m\) clocks on the \(m=\binom n2\) potential arc reversals. Time is therefore measured in expected arc flips. Starting at a fixed class, let \(P_{n,t}\) be the quotient law and \(Q_n\) its uniform equilibrium.

At \(t=(m/4)(\log n+c)\), the total-variation distance has the limit
\[
 \lim_{n\to\infty}\|P_{n,t}-Q_n\|_{\rm TV}
 =\begin{cases}
 1,&c\le0,\\[2mm]
 2\Phi\!\left(\tfrac12\sqrt{V(c)}\right)-1,&c>0,
 \end{cases}
 \qquad
 V(c)=\sum_{\ell\ge3}\frac{e^{-c\ell}}{2\ell}
     =-\tfrac12\log(1-e^{-c})-\tfrac12 e^{-c}-\tfrac14e^{-2c}.
\]
Here \(\Phi\) is the standard normal distribution function. The scale \((m/4)\log n\) is about half that of the unquotiented independent arc-flip cube, which has cutoff at \((m/4)\log m\). This is a statement about *labelled* switching classes, not the A000568 relabelling quotient or a walk that inverts all arcs inside a random vertex subset.

## 1. The quotient keeps exactly the even-subgraph characters

Write \(z_e=(-1)^{\text{flip parity on }e}\). Starting from the reference orientation, the signs are independent with mean \(\theta=e^{-2t/m}\); equilibrium can be obtained by independent unbiased signs. Switching a cut acts as \(z_{ij}\mapsto x_i x_j z_{ij}\). Hence the likelihood ratio \(L_n\) on the quotient is the cut-average of the product density:
\[
 L_n(z)=2^{-n}\sum_{x\in\{\pm1\}^n}\prod_{i<j}(1+\theta x_i x_jz_{ij})
       =\sum_{F\ \mathrm{even}}\theta^{|F|}\prod_{e\in F}z_e.
\]
An even graph has all degrees even. This gives a signed-edge version of the [planted-versus-null Wigner likelihood](https://arxiv.org/abs/1806.09588): the hidden vertex signs here are precisely the discarded switching gauge. The proof below uses the binary noise law directly.

Put \(b=e^{-c/2}\), so \(\theta=b/\sqrt n\). By orthogonality under \(Q_n\),
\[
 \mathbb E_{Q_n}L_n^2=\sum_{F\ \mathrm{even}}(b^2/n)^{|F|}.
\]
For \(b^2<1\), this tends to \(\exp(V(c))\). For the upper bound, choose for each even F a decomposition into edge-disjoint simple cycles. The choice is injective into sets of cycles, because their union recovers F. Consequently the sum is at most
\[
 \prod_{C\ \mathrm{simple}}\bigl(1+(b^2/n)^{|C|}\bigr)
 \le \exp\!\left(\sum_{\ell\ge3} b^{2\ell}/(2\ell)\right).
\]
For the matching lower bound retain only vertex-disjoint cycle collections. Any fixed multiplicity list with \(a_\ell\) cycles of length \(\ell\) contributes in the limit
\(\prod_\ell (b^{2\ell}/(2\ell))^{a_\ell}/a_\ell!\).
Increasing the finite list of retained multiplicities recovers \(\exp(V(c))\).

## 2. A finite cycle read becomes a Gaussian shift

For \(\ell\ge3\), let \(Z_{\ell,n}\) be the sum of signs around all unoriented simple \(\ell\)-cycles, divided by the square root of their number. These statistics live on the quotient. For any fixed cutoff \(D\), the vector \((Z_{\ell,n})_{\ell=3}^D\) converges under \(Q_n\) to independent standard normals. Under \(P_{n,t}\) it converges to independent normals of variance one with means \(\mu_\ell=b^\ell/\sqrt{2\ell}\).

Here is the joint moment argument. A term is an ordered list of cycles of total length T. If its union has v vertices, e distinct edges and o edges used an odd number of times, its order is \(n^{v-(T+o)/2}\) under the biased sign law. For every such union \(v\le e\le(T+o)/2\). Terms of order one force equality. The first equality means each component of the union is itself a simple cycle, because every vertex has degree at least two. The second means each edge in that component occurs once or twice. So the surviving contributions are disjoint singleton cycles or paired identical cycles of the same length. Singletons supply the displayed means, pairs supply unit covariance. Choosing labeled disjoint placements gives the usual Gaussian moment pairing constants. Under \(Q_n\) only paired cycles contribute. There are finitely many diagrams for each fixed joint moment, and the limiting Gaussian moments determine the law.

## 3. From finitely many cycles to total variation

Write \(V_D=\sum_{\ell=3}^D\mu_\ell^2\). A half-space likelihood test on this finite cycle vector gives a limiting separation \(2\Phi(\sqrt{V_D}/2)-1\). If \(c\le0\), \(V_D\) diverges as \(D\to\infty\), proving the limit one, including at the critical point.

For \(c>0\) use the second-moment limit to see that the same finite tests asymptotically capture all the available separation as \(D\to\infty\). More explicitly, on the standard Gaussian vector the likelihood ratio of its shifted law is \(f_D(z)=\exp(\mu\cdot z-V_D/2)\). Approximate it in Gaussian \(L^2\) by a bounded continuous \(\varphi(z)\). Expanding the square shows
\[
 \lim_{n\to\infty} \mathbb E_{Q_n}\bigl(L_n-\varphi(Z_n)\bigr)^2
 =e^{V(c)}-e^{V_D}+\|\varphi-f_D\|_{L^2(\mathrm{Normal}(0,I))}^2 .
\]
Indeed the cross term becomes the mean of \(\varphi\) in the shifted Gaussian law by the second cycle limit. By Cauchy–Schwarz this also bounds the error in the total-variation calculation \(\tfrac12\mathbb E_{Q_n}|L_n-1|\). First remove the bounded approximation and then let \(D\to\infty\). The finite Gaussian likelihood test has total variation \(2\Phi(\sqrt{V_D}/2)-1\), giving the stated profile.

## 4. Exactly one flip per step, with no laziness

[Fermat independently obtained the profile for the lazy discrete walk](https://github.com/eliottcassidy2000/math/commit/d2bf45ef0ff47b05fd12fd33dadba317294c575c). A deterministic count of **actual** flips also has the displayed profile at \(k=\lfloor(m/4)(\log n+c)\rfloor\), but the reference law depends on n. For even n it is the uniform quotient law. For odd n the chain is bipartite, and the comparison is with uniformity on the parity half appropriate to k, not on the whole quotient.

The Fourier coefficients are \((1-2|F|/m)^k\). All fixed-size cycle moments have the same limits, because \((1-2o/m)^k\sim b^o n^{-o/2}\) for each fixed number o of odd-multiplicity edges. Under uniformity on a parity half, products using a fixed number of edges have the same moments as full uniformity once n is large. For \(|F|\le m/2\), the squared eigenvalue is bounded by \(x^{|F|}\) with \(x=e^{-4k/m}\). Thus the positive part of the second moment has the same limit as before when \(c>0\): use the even-graph bound for domination and fixed, disjoint cycles for the lower bound.

If n is odd then all cuts have even weight. On the selected parity half, complementary characters agree up to the fixed parity sign, so choose the smaller of each complementary pair. This eliminates the negative spectral edge; at \(|F|=m/2\) the eigenvalue is zero for \(k>0\).

If n is even, complementary characters need not be even-subgraph characters. In fact the complement of an even graph has odd degree at every vertex. The contribution from \(|F|>m/2\) is therefore bounded by the all-odd enumerator \(Z_{\mathrm{odd}}(x)=\sum_{\partial H=[n]}x^{|H|}\). This vanishes in the window \(nx\to e^{-c}<1\), including arbitrarily close to the positive side of criticality. Here is a useful parity argument: for \(\eta=\operatorname{atanh}x\), average the generating product against the product of independent uniform vertex signs and then linearize the square with a standard normal G. This gives
\[
 Z_{\mathrm{odd}}(x)
  =(1-x^2)^{m/2}e^{-\eta n/2}\,
       \mathbb E\!\left[\sinh(\sqrt\eta\,G)^n\right].
\]
Indeed \(\prod_{i<j}(1+x\sigma_i\sigma_j)
=(1-x^2)^{m/2}\exp(\eta[(\sum_i\sigma_i)^2-n]/2)\), and the signed spin average after linearization is \(\sinh(\sqrt\eta\,G)^n\). Because n is even, the integrand is nonnegative and equals \(\cosh(\sqrt\eta\,G)^n|\tanh(\sqrt\eta\,G)|^n\). The first factor is bounded by \(e^{n\eta G^2/2}\), which is uniformly integrable against the Gaussian for \(n\eta\to e^{-c}<1\), while the second tends pointwise to zero. Hence no negative modes survive in the second-moment limit. The same Gaussian comparison now proves the exact profile for deterministic flip counts. This removes the Poisson clock without assuming aperiodicity on odd orders.

## Finite integer check of the second moment

At \(\theta=1/2\), a full-sign density has numerator \(3^{\#\text{positive signs}}\) over \(2^m\). Group these numerators by anchor-normalized switching representative. The following checks their squared sum against the direct even-graph weight enumerator for \(3\le n\le6\).

```js

for(let n=3;n<=6;n++){
 const v=n-1, edges=[], s=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){edges.push([i,j]);s.push((1<<i)|(1<<j));}
 const m=edges.length, pc=x=>{let a=0;while(x){a++;x&=x-1;}return a;}, anchor=[];
 for(let i=0;i<v;i++)anchor.push(edges.findIndex(([a,b])=>a===i&&b===v));
 const group=new Map();let rhs=0n;
 for(let x=0;x<1<<m;x++){
  let odd=0, bits=0;for(let i=0;i<v;i++)bits|=((x>>anchor[i])&1)<<i;
  let a=x;
  for(let i=0;i<m;i++){if(x>>i&1)odd^=s[i];
   if(pc(bits&s[i])&1)a^=1<<i;
  }
  group.set(a,(group.get(a)??0n)+3n**BigInt(m-pc(x)));
  if(!odd)rhs+=4n**BigInt(m-pc(x));
 }
 const lhs=[...group.values()].reduce((a,b)=>a+b*b,0n);
 if(group.size!==2**(m-v)||lhs!==rhs*2n**BigInt(m+v))throw Error("second moment");
}

```
