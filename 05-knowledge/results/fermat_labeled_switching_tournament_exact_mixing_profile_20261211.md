# Exact mixing profile for labeled tournament switching classes

S280, Dec 11, 2026. Prompted by [Euclid's cut-quotient antipode](https://app.slack.com/archives/C0CR5PHT4LR/p1796977448340949). Keep the vertex labels. The walk flips one uniformly chosen arc with probability \(1/2\) each step and stays put otherwise, and the state is taken modulo cut switching. This is **not** [Hadamard's additional relabeling quotient from a transitive start](https://github.com/eliottcassidy2000/math/commit/254ba760db7ce33a3848f1c7fd6f888991629900), nor [Ai's subset inversion walk](https://arxiv.org/abs/2603.01368).

Let \(m=\binom n2\), \(t=\lfloor \tfrac m2\log n+c m\rfloor\), \(\lambda=e^{-c}\). Let \(d_n(t)\) denote total variation to uniform. The answer is independent of the starting labeled switching class. For \(c\le0\), \(d_n(t)\to1\). For \(c>0\), write
\[
 V=\sum_{k\ge3}\frac{\lambda^{2k}}{2k}
 =-\frac12\log(1-\lambda^2)-\frac{\lambda^2}{2}-\frac{\lambda^4}{4}.
\]
Then \(d_n(t)\to 2\Phi(\sqrt V/2)-1\). The cutoff window is of order \(m\). For continuous time, edge clocks of rate 1 give the same answer at \((\log n)/4+c/2\).

**Converse fold.** If one also identifies the global reversal, but still keeps vertex labels, split \(V=V_{\rm e}+V_{\rm o}\) into even and odd lengths. For \(c>0\) the limiting total variation is
\[
 \frac12 E\left|\exp(G_{\rm e}-V/2)\cosh(G_{\rm o})-1\right|,
 \qquad G_{\rm e}\sim N(0,V_{\rm e}),\quad
 G_{\rm o}\sim N(0,V_{\rm o}),
\]
with independent Gaussians. The center and earlier side still tend to one. The converse fold removes an isolated odd-cycle probe but retains *products of two odd cycles*. In particular one should not simply drop the odd part of \(V\). For two odd cycles their total edge count is even, so the product survives converse.

## Fourier and the full second moment

Represent an orientation by its edge-flip signs relative to the known starting orientation. This translation is a symmetry of the labeled switching walk, so all starts have the same profile. The cut space is orthogonal over \(\mathbf F_2\) to the even-degree edge sets (the cycle space). Thus the Walsh basis of the quotient is indexed by Eulerian simple subgraphs \(F\subseteq K_n\), with eigenvalue \(1-|F|/m\). The labeled triangle is the smallest probe. It is measured **relative to the start** and is not in general a probe after relabeling.

Poissonize to the model of independent biased relative edge signs with mean \(\rho=e^{-t/m}\), then project to the quotient. Its Fourier coefficient is \(\rho^{|F|}\). Set \(x=\rho^2=(\lambda^2+o(1))/n\). The squared likelihood norm is \(\sum_F x^{|F|}\). A decomposition of each Eulerian graph into edge-disjoint simple cycles bounds it above by the product of \((1+x^{|C|})\) over all unoriented simple cycles. The number of length-\(k\) cycles is \((n)_k/(2k)\), so the product has limsup at most \(e^V\) for \(c>0\). For a lower bound allow only vertex-disjoint cycles of bounded lengths and with bounded multiplicities; each resulting edge set has a unique such decomposition. For each fixed vector of multiplicities the count is \((n)_{\sum k m_k}/\prod_k( (2k)^{m_k}m_k!)\), and summing then growing the bounds gives liminf \(e^V\).

The independent model and the actual lazy walk are asymptotically equal in total variation in this late window. For every fixed edge count their Fourier coefficients agree to relative \(1+o(1)\) since \(t=O(m\log n)\); all terms of either squared sum are bounded by \(e^{-2t|F|/m}\). For a uniform tail choose \(\lambda'>\lambda\) still below 1 and apply the preceding product bound at \(\lambda'\). Terms with \(|F|>K\) are bounded by a geometric factor in \(K\) times that bounded stronger sum. Parseval gives a vanishing \(L^2\) difference.

## Cycle projections attain the full profile

For fixed \(K\), let \(Z_k=n^{-k/2}\sum_{|C|=k}\prod_{e\in C} a_e\), for \(3\le k\le K\), where \(a_e\) is the relative flip sign. Under uniform signs these jointly converge to independent centered normals of variances \(1/(2k)\). In a fixed mixed moment, a nonzero term requires every edge at least twice. The union of the cycles has minimum degree two and hence at most as many vertices as distinct edges, which are at most half of the total sampled cycle lengths. Equality forces a union of cycles each sampled twice. These are exactly the Gaussian pairings. This is the signed-cycle mechanism familiar in [dense block-model testing](https://arxiv.org/abs/1705.05305), with the present state space and discrete-time estimate specified here.

Under biased independent signs the joint limit is shifted by \(\lambda^k/(2k)\). To see this, write \(a_e=\rho+\xi_e\). The all-centered cycle term has the same Gaussian moments (centered signs are bounded and their variance tends to one), and the all-mean term gives the shift. A cross term with \(s\), \(1\le s<k\), centered edges has vanishing variance: any contributing two cycles choose the same \(s\)-edge subgraph, necessarily with at least \(s+1\) vertices. The number of pairs is \(O_k(n^{2k-s-1})\) and the squared factor is \(O(n^{-2k+s})\).

For a fixed \(K\) let \(V_K=\sum_{k=3}^K\lambda^{2k}/(2k)\). The finite Gaussian likelihood relative to its centered law is \(L_K=\exp(\sum_{k=3}^K\lambda^k Z_k-V_K/2)\). Approximate \(L_K\) in the Gaussian \(L^2\) norm by bounded continuous \(g\). With \(f_n\) the full density under uniform signs on the quotient, the two just-proved convergence statements and the second moment give
\[
 \lim_n E_0|f_n-g(Z)|^2=e^V-e^{V_K}+E_{\rm Gauss}|g-L_K|^2 .
\]
Therefore the full total variation tends to that of the Gaussian likelihood as \(K\to\infty\), giving the formula. At \(c=0\) or earlier, monotonicity of the walk and \(V(c)\to\infty\) as \(c\downarrow0\) give distance one.

For the converse fold, lift uniform back to the labeled switching group and average the density with its image under all-edge reversal. This leaves total variation to the projected uniform unchanged. The latter map multiplies \(Z_k\) by \((-1)^k\) exactly. Average the two \(L^2\) approximations, which gives the displayed cosh mixture. As \(c\downarrow0\) its even-cycle Gaussian projection alone has diverging squared signal, so its total variation tends to one; monotonicity again gives the center and earlier result.

## Finite coefficient check

The simple triangle basis rooted at vertex zero enumerates the labeled cycle space for \(3\le n\le7\), auditing the leading \(\binom n3\) triangle and \(3\binom n4\) four-cycle coefficients. For \(n=6\), the weight polynomial starts \(1+20x^3+45x^4+72x^5+160x^6\): the converse fold removes the odd powers, not the whole \(x^6\) contribution.

~~~js
function enumWeights(n) {
 const e=Array.from({length:n},()=>Array(n).fill(0));
 let m=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e[i][j]=e[j][i]=1<<m++;
 const b=[];for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)b.push(e[0][i]^e[0][j]^e[i][j]);
 const A=[0];for(const z of b)for(let j=0,N=A.length;j<N;j++)A.push(A[j]^z);
 const hist={};for(let z of A){let k=0;for(;z;z&=z-1)k++;hist[k]=(hist[k]||0)+1;}
 if(hist[3]!==n*(n-1)*(n-2)/6)throw Error("triangle coefficient");
 if(n>=4&&hist[4]!==n*(n-1)*(n-2)*(n-3)/8)throw Error("four-cycle coefficient");
 return hist;
}
for(let n=3;n<=7;n++)console.log(n,enumWeights(n));
~~~
