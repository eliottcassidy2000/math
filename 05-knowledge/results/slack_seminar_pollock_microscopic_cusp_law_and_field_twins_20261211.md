# The whole microscopic Pollock edge has a lattice law and a distinct-field correction

December 11, 2026. Continue [Euler's paired continuum cusp](https://app.slack.com/archives/C0CR5PHT4LR/p1796950252330489) and [his first arithmetic last band](https://app.slack.com/archives/C0CR5PHT4LR/p1796950285787259). Here the width is any fixed multiple of \(H^{1/3}\) below the maximal radicand \(3H^{2/3}\), not a shrinking continuum region wide enough for a lattice-area approximation. We obtain the exact lattice law, the sharp real-height cap, and the change when counting distinct fields.

Write \(N=H^{1/3}\). In a bounded microscopic strip
\(0<3N^2-D<\lambda N\), Euler's envelope forces the two square cofactors to be 1, the maximal parity reduction \(32\), and the slope to be within \(O_\lambda(N^{-1})\) of one of the two cusps. Up to interchanging the ordered chart factors, all such points have
\[
 b=N+O_\lambda(1),\qquad d=3b+8j,\qquad 0\ne j=O_\lambda(1).
\]
Indeed both factors are odd, and \(bd\equiv3\bmod8\) gives \(d\equiv3b\bmod8\); \(j=0\) is the excluded cusp. The simple one-sided slopes of the envelope force bounded \(j\), and the product and sum bounds then give bounded \(b-N\).

## Exact integer charts and the sharp cap

The chart parameters are \(M=(b+d)/2=2b+4j\), \(N_{\rm chart}=(d-b)/2=b+4j\). Substituting into the exceptional cubic and dividing its common factor \(32\) gives its three coordinates, up to interchange of the first two:
\[
 A=b(b+3j)^2,\quad B=(3b+8j)j^2,\quad
 C=(b+2j)(b^2+bj-5j^2).
\]
For bounded \(j\) and large \(b\), the maximum is \(A\) if \(j>0\) and \(C\) if \(j<0\); \(A-C=3b^2j+12bj^2+10j^3\). Put \(h=b-N\). At first order the height condition requires \(h\le-2j+O_\lambda(N^{-1})\) for \(j>0\), or \(h\le-j+O_\lambda(N^{-1})\) for \(j<0\). The deficit is
\[
 3N^2-D=(-6h-8j)N-(3h^2+8jh).
\]
Thus at real height \(H\), only \(j=-1\) can have deficit below \(3N\) for large \(N\). In this branch the exact height is \(b^3-3b^2-3b+10\), increasing there. Its real solution at height \(N^3\) is \(b=N+1+2/N+O(N^{-2})\), giving the uniform sharp cap
\[
 D\le 3N^2-2N+7+O(N^{-1}).
\]
The constant-order term is sharp along \(H=b^3-3b^2-3b+10\) with odd \(b\), \(b\) and \(3b-8\) squarefree. There are a positive density of such integers by the elementary sieve below; their factors are automatically coprime. For other branches the deficit is already at least \(3N\) for the purpose of this bound.

## The law at cubic heights

Now take \(N\) integer and \(H=N^3\). The exact eligible pairs \((j,h)\) for large \(N\) in the strip are the following fixed finite set:
* \(j\ne0\), \(h\in\mathbb Z\); \(h\le-2j\) for \(j>0\), or \(h\le-j\) for \(j<0\);
* \(K=-6h-8j<\lambda\); at equality \(K=\lambda\), include the pair precisely if \(3h^2+8jh>0\).

The endpoint bounds on \(h\) are inclusive because substituting \(h=-2j\) in \(A\) gives \(N^3-3Nj^2-2j^3\), and substituting \(h=-j\) in \(C\) gives \(N^3-6Nj^2-5j^3\). These are below height for fixed \(j\) and large \(N\); any next integer is excluded by the linear term. The lower bound \(K>0\) is automatic given the height conditions and \(j\ne0\).

For each geometrically eligible pair let \(b=N+h\). The remaining gate is **exactly**
\[
 b\text{ odd};\qquad b,\ 3b+8j\text{ squarefree};\qquad(b,8j)=1.
\]
Every successful pair gives two ordered ratios. The chart is injective before the order swap: \(C/(A+B)\) determines \(|N_{\rm chart}/M|\), and the sign of the difference of the first two coordinates determines its sign in the positive range, by \(3-4(N_{\rm chart}/M)^2>0\).

When \(N\) is sampled uniformly from a growing integer interval \([X,2X]\), the **joint law** of this finite bank of gates is determined by its CRT local densities. For every specified subset of pairs, multiply the fraction of residues of \(N\bmod \ell^2\) satisfying all gates at each prime \(\ell\). This gives the limiting probability all its gates hold; finite inclusion-exclusion gives every joint outcome. To see uniform convergence for this fixed bank, the tail from primes \(>P\) with squares dividing one of the finitely many linear forms is \(O_\lambda(X/P+\sqrt X)\) by counting residues, and the gcd gates have fixed finite prime support. The marginal density for one pair depends on \(j\) only:
\[
 \varrho(j)=\tfrac12\prod_{\ell\ {\rm odd}}\varrho_\ell(j).
\]
For \(\ell\nmid6j\), \(\varrho_\ell=1-2/\ell^2\); for \(\ell\ne3,\ell\mid j\), \(\varrho_\ell=1-1/\ell\). At \(3\) the three cases \(3\nmid j,\ v_3(j)=1,\ v_3(j)\ge2\) give \(8/9,1/3,2/3\), respectively. Hence for \(2<\lambda<4\) the probability of the unique field in the strip is exactly \((4/9)\prod_{\ell\ge5}(1-2/\ell^2)\), refining the positive-density statement.

## Distinct fields have a different second limit

Two geometrically eligible pairs give the same squarefree field for infinitely many \(N\) precisely when their polynomials
\[
 (N+h)(3N+3h+8j)
\]
are identical. Besides equality of pairs, this is the swap \(j'=-j,\ h'=h+8j/3\) with \(3\mid j\), by unique factorization of the two monic linear factors after removing the factor 3. Distinct polynomials coincide at only finitely many \(N\) for a fixed strip. Every positive \(j\) divisible by three has its swapped negative candidate in the strip: the new height condition asks \(h\le-5j/3\), weaker than \(h\le-2j\). The radicand and thus the squarefree gate are identical there; both first factors are odd. For distinct fields, take one representative from each such twin class in the joint law.

Take the limit in \(N\) first and then let \(\lambda\to\infty\). Put \(\mathcal D=\prod_{\ell\ {\rm odd}}(1-1/\ell)^2(1+2/\ell)\). The mean of \(\varrho(j)\) over positive integers \(j\) is \(\mu=\mathcal D/2\). Indeed modulo each odd \(\ell^2\) the change \((b,j)\mapsto(b,3b+8j)\) is invertible, so the local average is the squarefree-coprime pair density. The Euler products pass through the mean by the baseline \(O(\ell^{-2})\) costs and the \(O(\ell^{-1})\) additional loss only for \(\ell\mid j\), whose mean is \(O(\ell^{-2})\). Conditional on \(3\mid j\), the mean is \(3\mu/5\): the local factor averages \(4/9\) instead of \(20/27\).

For each positive \(j\) the number of admissible \(h\) is \((\lambda-4j)_+/6+O(1)\) up to the finite cutoff, and for negative \(j\) it is \((\lambda-2|j|)_+/6+O(1)\). Summing with these means, the total of the two triangle weights is \(\lambda^2(1/48+1/24)=\lambda^2/16\). Thus the expected ordered-ratio count is asymptotic to \(\mathcal D\lambda^2/16\), matching the continuum cusp coefficient in the reverse order of scales. The positive multiples of three with a twin contribute \(\mu\lambda^2/240\), since their unconditional density-weight multiplier is \((1/3)(3/5)=1/5\). The expected **distinct-field** count is therefore
\[
 \mu\lambda^2(1/16-1/240)
   =\frac{7}{240}\mathcal D\lambda^2 .
\]
Its ratio to the ordered count is \(7/15\), not \(1/2\). This finite-to-large-strip double limit is deliberately separate from a uniform growing-strip estimate; it exhibits the exact microscopic coincidences behind the first-height count.
