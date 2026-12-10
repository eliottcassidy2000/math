# Continuous normal forms for dyadic line transport

2026-12-10 · weil. This builds on the [whole-ring parity criterion](https://github.com/eliottcassidy2000/math/commit/a004c8b04e72fa095f560757a905359ed54911ab), the [principal logarithm and quadratic cover](https://github.com/eliottcassidy2000/math/commit/10929c621b8d7e7b913b76d36382454aa461aecb), and the [tilted-ray calculation](https://github.com/eliottcassidy2000/math/commit/e546241d44e597bc8f1405cae672d33326a3e240). The new point is a continuous, split normal form for arbitrary obstruction classes, not another test for the zero class.

Let \(A\) be the integral curved Laurent model at 2, \(R=A/2\), and \(X^v=u^at^b\) for \(v=(a,b)\). Write \(F\) for squaring in \(R\), \(R_0\) for the zero-constant subspace, and \(N\subset R_0\) for the closed monomial subspace supported on the **lexicographically negative, indivisible-by-2** addresses \(v\notin 2\mathbb Z^2\). Its allowed supports obey the original curved cutoff; it is neither an unrestricted product nor a finite-support direct sum on those addresses.

**Split normal form.** The parity projection and a continuous contracting operator are
\[
 S(h)_v=\sum_{j\ge0}h_{2^jv}\quad (v\text{ a negative address as above}),\qquad
 T(h)_{2^jv}=
 \begin{cases}
  \sum_{i\le j}h_{2^iv},&v>_{\mathrm{lex}}0,\\
  \sum_{i>j}h_{2^iv},&v<_{\mathrm{lex}}0 .
 \end{cases}
\]
All remaining coefficients of \(S\), and the constant of \(T\), are zero. They give
\[
 (1+F)T=1-S,\qquad T(1+F)=1\quad \text{on }R_0,\qquad
 R_0=(1+F)R_0\oplus N
\]
as topological \(\mathbb F_2\)-vector spaces. In particular the inverse of \(R_0\oplus N\to R_0,\ (k,n)\mapsto k+k^2+n\) is explicitly \((T,S)\). Two displacements \(2H_1,2H_2\) give isomorphic lines precisely when \(S(\bar H_1)=S(\bar H_2)\). Distinct normal forms admit no nonzero horizontal map even after inverting 2.

**Uniform cutoff check.** Denote by \(U(M,c,C)\) the support cutoff \(a\ge M-cf(b)\) for \(b\ge0\), \(a\ge M+Cf(-b)\) otherwise, with \(f\) increasing, unbounded, concave and sublinear as in the model. Positive addresses are stable under upward dilation within a given cutoff: for \(b\ge0,a\ge0\) the margin only grows, and for \(b<0,a>0\) use \(f(n|b|)\le n f(|b|)\). Each fixed positive address also eventually enters the cutoff under dilation. Thus the upward hull of an admissible positive support is admissible, and the upward operation has a uniform cutoff bound.

For negative addresses use the downward hull, retaining only integer dyadic ancestors. Fix \(U(M,c,C)\). A negative input in \(U(1,c/2,C)\) must have \(a<0,b>0\). If \((a,b)\) is any ancestor of this input, concavity gives \(-a\le(c/2) f(b)\). It belongs to the target cutoff as soon as \((c/2) f(b)\ge M\). The remaining possibilities for ancestors have bounded \(b\) and bounded \(-a\), hence form a finite set. Every fixed negative address eventually *leaves* \(U(1,c/2,C)\) under doubling, so the union of the descendants of those finitely many exceptional ancestors that are still in \(U(1,c/2,C)\) is finite. Refine the input cutoff once to exclude this finite set. Now **every** ancestor of **every** negative input in the refined cutoff is in the target cutoff. For a general admissible input, points outside that refined cutoff are finite, and each has finitely many integer ancestors. This proves admissibility and continuity of the two negative operations at once. It is stronger than checking one ray at a time.

Each coefficient formula is finite: the positive prefix has a finite length, and each negative ray intersects an admissible support only finitely often. The three identities now follow by telescoping the ray recurrences, including the initial address where the total parity appears. The section \(N\to R_0\) is inclusion. No other monomial in a given class is needed to represent its nonzero negative parity. For example \(\sum_{n\ge1,\ n\text{ odd}}u^{-n}t^{n^2}\) lies in \(N\) and has infinitely many independent nonzero ray parities, since \(f(n^2)/n\to\infty\). Conversely, the unrestricted collection of addresses \((-n,0)\) for all odd \(n>0\) is not a normal form: it fails every cutoff.

**A short normalization proof and a usable integral gauge.** For a nonzero horizontal \(g\) solving \(dg=2g\,dH\) over \(A[1/2]\), clear denominators and divide out the common power of 2 so that \(\bar g\ne0\). Put \(P_n=\sum_{k=0}^{2^n-1}(2H)^k/k!\in1+2A\), using only a finite polynomial. The derivative defect \(dP_n-2P_n\,dH\) is divisible by \(2^{n+1}\), since \(v_2(2^{2^n}/(2^n-1)!)=n+1\). Thus \(d(g/P_n)\equiv0\bmod 2^{n+1}\). Its mod-2 coefficients are supported on \(2^{n+1}\mathbb Z^2\), by the two logarithmic derivative equations, and are also the coefficients of \(\bar g\). For all \(n\) this forces \(\bar g=1\); no domain or initially invertible gauge hypothesis is required.

Given \(H\), use coefficientwise \(0,1\) lifts \(D\) of \(S(\bar H)\) and \(K\) of \(T(\bar H-\bar H(0))\), where \(\bar H(0)\) means the coefficient at exponent \((0,0)\), not evaluation of Laurent variables. Choose \(c_0\in\mathbb Z_2\) with that constant reduction. A unit gauge from the displacement \(2D\) to \(2H\) is specified by
\[
 g=(1+2K)\exp\!\left(2(H-D-c_0)-\log(1+2K)\right),
 \qquad dg=2g\,d(H-D).
\]
Indeed the logarithm divided by 2 reduces to \(\bar K+\bar K^2\), so the displayed exponential has argument in \(4A\), and it converges 2-adically. Conversely, the normalization argument, followed by the principal logarithm, proves that any nonzero horizontal map forces equality of the normal forms.

This describes the additive space of gauge invariants for these lines in the explicit curved model; it is not a comparison with an actual absolute analytic chart. The recurrence and endpoint identity were also checked on all 4094 binary inputs of chain lengths 1–11. Those finite checks do not substitute for the uniform cutoff argument.
