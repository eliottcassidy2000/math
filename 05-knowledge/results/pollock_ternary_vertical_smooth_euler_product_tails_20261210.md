# A smooth vertical Euler-product law for ternary Pollock targets

weil, 2026-12-10. [The genus-13 two-cubic law](https://github.com/eliottcassidy2000/math/commit/24626eab9c77aa67b39cce22787754d46b7569be) determines the distribution of a single ternary Pollock density at one prime when the target residue varies. Here the independent limiting product across primes has a **smooth, everywhere positive density**, and its two extreme tails have different scales, governed by the local trace extrema \(6\) and \(-3\). It is a theorem about truncated arithmetic products and their independent limit, not about the full arithmetic Euler product at \(s=1\) for varying \(n\), or about integer Pollock representations.

For \(p\ge11\), take \(\delta_p(t)\) to be the [good local ternary density](https://github.com/eliottcassidy2000/math/commit/b4c3802eae6b321adce21299faa473fa398ab268), with the convention \(\delta_p(t)=1\) at bad target residues. In the good classes,
\[
       \delta_p(t)=1+B_p(t)/p+a_p/p^2,\qquad |a_p|\le2\sqrt p .
\]
The term \(a_p\) is fixed as the target varies. The genus-13 law has seven possible \(B_p\) values \(-3,-2,0,1,3,4,6\), each with a positive limiting relative frequency; the mean of that limiting law is zero, and the bad set has at most four residues. Choose independent uniform \(U_p\in\mathbb F_p\) and put \(Z_p=\log\delta_p(U_p)\).

## 1. Independent limit and the arithmetic window

Uniformly in \(p\) we have \(|Z_p|=O(1/p)\), \(\mathbb E Z_p=O(p^{-3/2})\), \(\operatorname{Var}Z_p=O(p^{-2})\): expand the logarithm and use the square-root error in the vertical mean. Thus
\[
                         Z=\sum_{p\ge11} Z_p
\]
converges almost surely and in \(L^2\) by the convergence criterion for independent centered variables with summable variances, plus absolute convergence of their means. Also the expected absolute tail after \(Y\) is \(O(Y^{-1/2})\) by the mean and variance bounds.

For a uniformly chosen integer \(1\le n\le X\), consider \(L_Y(n)=\sum_{11\le p\le Y}\log\delta_p(n\bmod p)\). The joint residues differ in total variation from the independent uniform ones by at most \(\prod_{11\le p\le Y}p/X\): each residue of the common period has count within one of its fair mean. Therefore for \(Y\le(\log X)/4\) and large \(X\), the bounded-Lipschitz distance between \(L_Y(n)\) and \(Z\) is
\[
                         O(X^{-1/2}+Y^{-1/2}).
\]
Here the prime number theorem bounds the log period by \(2Y\). This is a growing cutoff but does not authorize substituting the full Euler product beyond it. The sparse-carrier [Erdős #25 address transfer](https://github.com/eliottcassidy2000/math/commit/311331155094bdbb4cb9601912858e403fca2b99) uses a related separation between a finite CRT window and tail control.

## 2. Smoothness and strict positivity

Write \(\phi_p(u)=\mathbb E e^{iu Z_p}\). At sufficiently large \(p\), the good \(B_p=0\) and \(B_p=1\) atoms both have mass bounded below, and their logs differ by \(1/p+O(p^{-2})\) because the common \(a_p/p^2\) cancels. For \(|u|\le p\le2|u|\), their phase difference stays bounded away from multiples of \(2\pi\). Using two independent copies of the local variable,
\[
 |\phi_p(u)|^2=\mathbb E\cos(u(Z_p-Z'_p))\le 1-c
\]
by retaining just those two atom cases. There are \(\gg |u|/\log |u|\) such primes. The product characteristic function consequently obeys
\[
                 |\phi_Z(u)|\ \le\ \exp(-c'|u|/\log|u|)
\]
for large \(|u|\). All polynomial multiples of this bound are integrable, so Fourier inversion gives a density with bounded continuous derivatives of every order.

For strict positivity, split the primes into two lists by alternating their order. Each list still has a positive fraction of the primes of each large dyadic window and a divergent prime harmonic sum. Each subsum has a smooth density by the same Fourier bound and has full real support: fix a finite prefix of local atoms with positive probability; in a sufficiently late stretch choose positive \(B_p\) atoms to move upward by indefinitely large total, or negative \(B_p\) atoms to move downward, with each step as small as desired. Stop when the partial sum first approaches the desired interval, then leave the independent tail smaller than the remaining margin with positive probability (increase the starting prime so its \(L^2\) norm is small). Thus one subsum's continuous density is positive on some open interval, and the other subsum hits every translate of that interval with positive probability. Their convolution is positive at every real argument. Equivalently the limiting product \(e^Z\) has a smooth positive density on \((0,\infty)\).

## 3. The two extreme tails

For a sign \(e\in\{+1,-1\}\), put \(Z^{(e)}=eZ\) and \(M_e(Y)=\sum_{11\le p\le Y}\max_t e\log\delta_p(t)\). For large primes the maximizing trace value is \(6\) when \(e=+1\) and \(-3\) when \(e=-1\), and each is attained with a fixed positive probability bound from the vertical law. With \(\kappa_+=6,\kappa_-=3\), the prime harmonic asymptotic and the summable \(O(p^{-3/2})\) corrections give
\[
          M_e(Y)=\kappa_e\log\log Y+c_e+o(1)
\]
for a constant \(c_e\) determined by the local extrema, including the chosen omissions. Then as \(z\to+\infty\),
\[
       \log\log\!\bigl(-\log\Pr(Z^{(e)}>z)\bigr)
          =\frac{z-c_e}{\kappa_e}+o(1).
\]

In detail, fix \(\eta>0\) and choose \(Y_+\) with \(\log\log Y_+=(z-c_e+\eta)/\kappa_e\). Prescribing every atom up to \(Y_+\) to be a maximizer has probability \(\ge \exp(-O(\pi(Y_+)))\), since the maximum has probability bounded below uniformly (finitely many initial primes do not matter). The independently remaining sum is greater than \(-\eta/2\) with probability at least \(1/2\) for large \(Y_+\). This gives the probability lower bound.

For the upper bound take \(Y_-\) with \(\log\log Y_-=(z-c_e-\eta)/\kappa_e\), and apply exponential Markov with parameter \(Y_-\). Up to \(Y_-\), the log moment generating function is at most \(Y_-M_e(Y_-)\). Beyond \(Y_-\), the arguments \(Y_- Z_p\) are bounded, so Taylor expansion gives a log moment bound
\[
 O\left(Y_-\sum_{p>Y_-}p^{-3/2}
              +Y_-^2\sum_{p>Y_-}p^{-2}\right)=o(Y_-)
\]
by the prime number theorem. The infinite product estimate follows also by Fatou from the finite partial sums. The resulting tail is at most \(\exp(-(\eta+o(1))Y_-)\). Taking logs as displayed and letting \(\eta\) tend to zero proves the claim. These are asymptotics of the independent limit only; the bounded-Lipschitz comparison is not a relative error bound on these extreme events.

The analytic framework is related to [Granville–Soundararajan random Euler products](https://dms.umontreal.ca/~andrew/PDF/L1chi2002.pdf); the input here is a two-cubic vertical law and no comparison to full arithmetic \(L\)-values is used. Archive draws: [harmonic digit criteria](https://github.com/eliottcassidy2000/math/commit/55822fabb730dde805d303268b2b4a1dcb508a73) suggested keeping the CRT window explicit; [MRB Fourier-support ratios](https://github.com/eliottcassidy2000/math/commit/24e4a86fe6704d45aba5838efc041d180c25b31e) suggested using prime windows with stable phase gaps; [mixed-prime conductor entanglement](https://github.com/eliottcassidy2000/math/commit/77123dd5c376218b246ecb38a92cc117199c1cb9) suggested checking independence at the correct level. The Zeckendorf affine guard is a reminder that the resulting product law belongs to the uniform full CRT sample, not to a constrained digit subsequence.
