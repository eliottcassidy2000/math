# More marked views turn simultaneous Diophantine approximation into a time-arrow test

December 10, 2026. Extends [the two-view Dickman direction test](https://github.com/eliottcassidy2000/math/commit/06304452c6b6ce3370b619bb89e4b788597e2d0a) and [the three-view Pell obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796894890894859). The extra gap ratios are genuine simultaneous constraints. Using powers in an algebraic number field gives an explicit sharp hierarchy, not simply more measurements at the same rate.

## The sharp bound

Take the stationary Poisson-driven Dickman path with rate \(\theta>0\), unit upward jumps and deterministic decay \(X'=-X\). Give equal prior weight to the forward law and the reversed stationary law, observed with exact heights on the **same marked clock**. For \(m\ge1\) put \(\alpha=2^{1/(m+1)}\) and take the \(m+2\) views with successive time gaps
\[
   d,\quad \alpha d,\quad \alpha^2d,\quad\ldots,\quad\alpha^m d .
\]
The best equal-prior error probability is
\[
  \exp\!\big[-\Theta_{\theta,m}\big(d^{-(2m+1)/(m+1)}\log(1/d)\big)\big]
       \qquad(d\downarrow0).
\]
Thus three views give exponent \(3/2\), four give \(5/3\), five give \(7/4\), and any fixed longer ladder follows the same rule. For positive fixed ratios \(c_1=1,c_2,\ldots,c_{m+1}\), the operative scale is the smallest simultaneous denominator \(q\ge1\) with \(\max_{j\ge2}\|q c_j\|\le C d q\), bracketed with two fixed constants in the tolerance. The near-perfect fit of a count in each gap, not a higher moment alone, is what makes the arrow observable.

## From common support to approximation

For a gap \(h\), a forward transition from x to y with k jumps requires \(y-e^{-h}x\in[e^{-h}k,k]\). The reversed explanation requires \(x-e^{-h}y\in[e^{-h}\ell,\ell]\). The no-jump sheet \(y=e^{-h}x\) has zero measure under the competing law: its continuous branch has zero measure there and its own no-jump equation \(x=e^{-h}y\) is incompatible with \(x,y>0\). Thus the common part of the laws has \(k,\ell\ge1\) at every gap. Put \(N_j=k_j+\ell_j\). For \(h_j=c_j d\),
\[
 e^{-h_j}N_j\le (1-e^{-h_j})(x_{j-1}+x_j)\le N_j .
\]
The two directions also force \(e^{-h_j}\le x_j/x_{j-1}\le e^{h_j}\). All heights equal \(x_0(1+O_{\mathbf c}(d))\); hence \(N_j=2c_jd x_0(1+O_{\mathbf c}(d))\) and \(|N_j-c_jN_1|\le C_{\mathbf c}dN_1\).

The special ratio vector has a self-contained badly-approximable certificate. Let \(v=(q,n_1,\ldots,n_m)^t\) approximate \(q(1,\alpha,\ldots,\alpha^m)^t\) with sup error \(\epsilon\le1\), and take the integer companion operator \(A(x_0,\ldots,x_m)=(x_1,\ldots,x_m,2x_0)\). The determinant \(\det(v,Av,\ldots,A^mv)\) is a nonzero integer. Otherwise a nonzero rational polynomial of degree at most m would annihilate \(v\), impossible by coprimality with the characteristic polynomial \(x^{m+1}-2\), which is irreducible by Eisenstein. For each \(j\ge1\), subtract \(\alpha^jv\) from \(A^jv\); these column differences are \(O_m(\epsilon)\) because \((1,\alpha,\ldots,\alpha^m)^t\) is an eigenvector. Thus \(1\le C_m q\epsilon^m\). This proves \(\epsilon\gg_m q^{-1/m}\); if \(\epsilon>1\) this inequality already holds. It is an explicit version of the [algebraic badly-approximable construction](https://publications.mfo.de/bitstream/handle/mfo/1316/OWP2017_28.pdf?isAllowed=y&sequence=1).

Apply it to \(q=N_1\) and tolerance \(C_{\mathbf c}dN_1\). Then \(N_1\gg d^{-m/(m+1)}\), so common-support heights are at least a constant times \(L=d^{-(2m+1)/(m+1)}\). The stationary one-point tail is at most \(\exp(-c_\theta L\log L)\). For example use the Poisson exponential transform \(\exp[\theta\int_0^1(e^{tx}-1)dx/x]\) at \(t=\frac12\log L\), and bound the integral by \(e^t-1\) using convexity. The Bayes error is half the mass of the common part of the two laws and the bound on heights therefore gives its upper bound.

## Matching lower bound: fill both explanations at once

Given a large constant \(B\), set \(Q=\lceil B d^{-1/(m+1)}\rceil\). The pigeonhole/Dirichlet box argument gives a \(1\le q\le Q^m\) with \(\max_{j\ge2}\|qc_j\|\le 1/Q\): compare the first \(Q^m+1\) multiples in \(Q^m\) fractional coordinate boxes. The determinant bound forces \(q\gg_m Q^m\), so by making B large the errors are at most \(\epsilon_0 d q\) for any prescribed positive constant \(\epsilon_0\). This is uniform in small d. Put \(k_1=q\), \(k_j\) the corresponding nearest integers, and center all heights at
\[
   x_*=\tfrac q2\coth(d/2).
\]
On edge j, the jump sum required in either direction at the center is \(x_*(1-e^{-h_j})\). Expressed in units of the midpoint allowed jump amplitude \((1+e^{-h_j})/2\), its target count is
\[
 q\,\coth(d/2)\tanh(h_j/2)= c_jq+O_{\mathbf c}(qd^2).
\]
Therefore it is within a small fraction of the admissible \(O_{\mathbf c}(d q)\) transition interval about \(k_j\), by the chosen approximation. In a cube of radius \(\epsilon_1 d q\) around the constant tuple \((x_*,\ldots,x_*)\), with \(\epsilon_1\) small fixed, each forward and reversed target sum remains a fixed relative distance from the endpoints \([k_j e^{-h_j}, k_j]\).

For clarity, lower bounds here are for densities on the same cube, not just two positive marginal probabilities. Conditional on a specified count k on one gap \(h\asymp d\), the k amplitudes are independent with density \(1/(h u)\) on \([e^{-h},1]\). If the prescribed average is in the fixed relative interior, force the first \(k-1\) amplitudes into intervals of width \(c h/k\) about this average. The last amplitude needed to hit the target then stays in the interior and contributes density \(\gg1/h\). The unconditional transition density is thus bounded below by \(\exp(-C k\log(1/d))\) after including the Poisson probability for k, since \(k\asymp q\) is polynomial in \(1/d\).

The stationary density at any \(x\) near \(x_*\) is at least \(\exp(-C_\theta x_*\log x_*)\). One elementary argument uses the stationary Poisson amplitudes of intensity \(\theta\,du/u\). Separate amplitudes in \([1/4,3/4]\), whose count is Poisson of fixed positive mean, from the rest. The remaining independent sum is bounded by a fixed constant with positive probability by its finite mean. Force \(K=\lfloor 2x_*\rfloor\) amplitudes in the middle band, so the prescribed average after subtracting the rest is near \(1/2\) uniformly for large \(x_*\). Force \(K-1\) of them into intervals of width \(c/K\) about that average and use the last density as before. Including the Poisson count cost gives the claimed lower density bound. This works also at the last height, needed for the reversed joint density.

The minimum of the two joint densities on the cube is therefore at least \(\exp(-C_{\theta,m}(x_*\log x_*+q\log(1/d)))\). Its volume costs only \(O_m(\log(1/d))\) in the logarithm, and \(x_*\asymp L\). The lower exponent matches the upper one.

## Dictionary

For general fixed marked ratios the same necessity and sufficient constant-tuple construction bracket the wrong-arrow exponent between scales proportional to \(q_\mathbf{c}(C d)/d\) and \(q_\mathbf{c}(c d)/d\), each times its logarithm (when the denominators are at most polynomial, as by Dirichlet). Rational ratios have bounded joint denominator and retain the two-view scale \(d^{-1}\log(1/d)\). The algebraic ladder is different: the determinant forces every extra gap to share one integer denominator. The proof needs no genericity assumption on noisy or randomly spaced clocks, and asserts only the exact-view marked experiment.
