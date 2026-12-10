# The entropy–accuracy frontier for marginally uniform XOR layers

2026-12-10. The [balanced coordination result](https://github.com/eliottcassidy2000/math/commit/2cc7739ef1b83c4237c85bfa633043b7e4cabb0d) finds the price of an exactly uniform XOR law and the separate price of fixing just the Hamilton word. Here is the **entire optimum between full repair and no repair**, with an exact finite rule and a universal critical curve. Each individual layer stays uniform on its prescribed size. This concerns the common-phase XOR model, not arbitrary closing permutations.

## Finite answer: clip the reference likelihood from both sides

Let \(P\) denote the XOR law under independent fixed-size layers, and let \(U\) be any target invariant under coordinate permutations, such as uniform on the parity class. If an output law \(Q\ll P\) is invariant, the smallest total correlation of a coupling with that output is \(D(Q\Vert P)\): disintegrate along the XOR fiber and keep the independent conditional law there. This preserves each single-layer marginal by coordinate symmetry. Conversely data processing bounds any coupling, even if not symmetric. An arbitrary optimal coupling may be symmetrized by averaging the simultaneous coordinate relabelings, without increasing divergence or distance to \(U\). The same reduction works for a strictly convex \(f\)-divergence cost against the independent product, by conditional Jensen; keep its original conditional law for equality.

Thus at permitted TV error \(\epsilon\) minimize \(D(Q\Vert P)\) over \(\operatorname{TV}(Q,U)\le\epsilon\). The least feasible error is \(U(\operatorname{supp}P^c)\). For unequal layer sizes this can be positive (with two sizes \(a,b\), the reachable weights are precisely the integers of parity \(a+b\) between \(|a-b|\) and \(\min(a+b,2h-a-b)\)). At \(\epsilon\ge \operatorname{TV}(P,U)\) the cost is zero. In the strictly interior range choose \(l\le1\le r\) by
\[
 \sum_x(lP_x-U_x)_+=\epsilon,\qquad
 \sum_x(U_x-rP_x)_+=\epsilon .
\]
Then the unique minimizing distribution is
\[
              Q_x=\max\{lP_x,\min\{U_x,rP_x\}\}.
\]
At endpoint thresholds use limits, and put \(Q=0\) on unsupported words. The positive and negative deviations from \(U\) both sum to \(\epsilon\). To see optimality, for each word minimize \(P_x f(q/P_x)+\gamma q+\eta|q-U_x|\) over \(q\ge0\) with \(\gamma=-(f'(r)+f'(l))/2\) and \(\eta=(f'(r)-f'(l))/2\). Above and below \(U_x\) the derivative fixes \(q=lP_x\) and \(q=rP_x\), respectively; otherwise the minimum is at the corner. Summing gives optimality because the mass and TV constraints bind. This is a direct [information projection](https://web.mit.edu/course/6/6.291/www/handouts/csiszar_Idiv.pdf) calculation; notably **the clip does not depend on which strictly convex differentiable divergence was used** (restrict to \(Q\ll P\)). For exchangeable XOR it uses only two one-dimensional sums over weights.

## Critical curve at half filling

Let \(B\ge2\) be fixed, \(h\) even, and all layers have size \(h/2\). Put \(\delta_h=h^{1-B}\), and write \(\varphi,\Phi\) for the standard normal density and cdf. For \(0<\rho<\varphi(1)\), permit \(\epsilon_h\sim\rho\delta_h\). Define \(A=(Z^2-1)/2\), \(Z\sim N(0,1)\), and choose \(\alpha,\beta>0\) from
\[
   \mathbb E(A-\alpha)_+=\rho,\qquad
   \mathbb E(-A-\beta)_+=\rho .
\]
Then the minimum total correlation in nats satisfies
\[
 \boxed{\delta_h^{-2}\,D(Q\Vert P)\ \longrightarrow\
 J(\rho)=\tfrac12\mathbb E[\operatorname{clip}(A,-\beta,\alpha)^2]} .
\]
The curve is independent of \(B\), including its parity, after the indicated change of scale. The endpoint values are \(J(0)=1/4\) for exact repair and \(J(\varphi(1))=0\); at every larger limiting tolerance no positive scaled cost is needed.

For proof, set \(A_h=(P/U-1)/\delta_h\). The [balanced Fourier expansion](https://github.com/eliottcassidy2000/math/commit/2cc7739ef1b83c4237c85bfa633043b7e4cabb0d) gives distributional and second-moment convergence under \(U\) to \(A_B=(-1)^B A\). The positive-part functions in the two threshold equations at \(l=1-\alpha'\delta_h,\ r=1+\beta'\delta_h\), divided by \(\delta_h\), converge to the respective positive-part expectations for \(A_B\). First moments are uniformly integrable; also \(P/U\to1\) in \(L^2(U)\). Strict monotonicity at interior thresholds gives convergence of the scaled clip endpoints. For even \(B\) these are \(\alpha,\beta\) as displayed; for odd \(B\) they swap. Under \(P\), and likewise under \(U\), the normalized correction \((Q/P-1)/\delta_h\) converges to minus the clipped \(A_B\): where \(Q=U\), this uses \((U/P-1)/\delta_h=-A_h/(P/U)\). Its absolute value is uniformly bounded by the scaled finite clip endpoints. The expansion \((1+t)\log(1+t)-t=t^2/2+O(t^3)\) then proves the formula. Reflection changes neither squared clip nor its expectation. A smooth \(f\)-divergence with \(f''(1)>0\) would multiply the limit by \(f''(1)\) under the convention above. No expansion at the rare pointwise likelihood spike is needed. At \(\rho=0\) exact repair is the known endpoint; for any \(\epsilon_h=o(\delta_h)\), monotonicity and interior limits also squeeze the same value. The other endpoint follows by the same monotonicity.

The curve's two ends have different shapes. As \(\rho\downarrow0\),
\[
 J(0)-J(\rho)\sim \rho\log(1/\rho).
\]
The upper clipping threshold grows as \(\log(1/\rho)\) by the Gaussian tail, and the saving there is \(\alpha\rho+\frac12\mathbb E(A-\alpha)_+^2\); the second term and the saving on the bounded lower tail are \(O(\rho)\). At the other end, with \(g=\varphi(1)-\rho\downarrow0\),
\[
 J(\rho)\sim \frac{g^2}{2}
       \left(\frac1{2\Phi(-1)}+\frac1{1-2\Phi(-1)}\right).
\]
Here \(\mathbb E(A)_+=\mathbb E(-A)_+=\varphi(1)\), and the two small clip thresholds are \(g/\Pr(A>0)\) and \(g/\Pr(A<0)\) to first order.

## Impose the Hamilton word as well without changing the curve

On even total parity let \(u=U(\{0\}),p=P(\{0\})\). Impose \(Q(\{0\})=u\) in addition to the same bulk TV tolerance. The exact price splits as
\[
 d(u\Vert p)+(1-u)\, F_{P',U'}\!\left(\frac{\epsilon}{1-u}\right),
 \qquad
 F_{P',U'}(e)=\min_{\operatorname{TV}(Q',U')\le e}D(Q'\Vert P'),
\]
where primes denote conditioning on the nonzero words and \(d\) is the binary divergence. This follows from the mass constraint and KL chain rule; the same two thresholds solve the primed problem. It also respects all fixed-size marginals since the marked word zero is fixed by coordinate permutations. Deleting this atom changes neither critical curve: \(u\) and \(p\) are exponentially small at fixed \(B\ge2\), the displayed binary term is exponentially small, and the normalized Fourier expansion on the complement retains the same limit and second moment (conditioning multiplies the likelihood by \(1+O(p+u)\)). For a **specified nonzero word**, the marginal symmetry argument no longer applies, as the [marked-word repair](https://github.com/eliottcassidy2000/math/commit/0343262f99b5af1f36c4368cd85c9ecca1662384) shows. Requiring every proper subset of layers to remain independent [also imposes new constraints](https://github.com/eliottcassidy2000/math/commit/02f635b9de547520965945cbdafe2a5f3f632416); no claim of optimality for that stronger problem is made here.

## Finite check

For \(h=64,128,256,512\), \(B=2,3\), and \(\rho=.05,.12,.20\), compute the weight law by independent-layer hypergeometric convolution: at current XOR weight \(w\), the next weight is \(w+h/2-2j\) with probability \(\binom wj\binom{h-w}{h/2-j}/\binom h{h/2}\). Apply the two threshold equations directly to the weight law and check mass one and TV residual (24 cases; residuals below \(10^{-12}\) in numerical arithmetic). At \(h=512\), the three scaled \(B=2\) costs are \(0.12084,0.04128,0.00434\); the limiting curve values are \(0.12050,0.04117,0.00429\) by Gaussian quadrature. This is a numerical check of the analytic formula, not an input to it.

The [two-arc Hamilton diffusion obstruction](riemann_cayley_random_layers_sharp_diffusive_wrap_obstruction_20261210.md) is another instance of finding the information needed for one marked output before bounding the entire law. Here that reduction is an exact entropy optimization, with a different family of permutations and no diffusive assertion.
