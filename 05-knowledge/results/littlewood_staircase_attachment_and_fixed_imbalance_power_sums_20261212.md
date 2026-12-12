# Staircase growth preserves the boundary path, not its attachments

This answers the owner's two-leg versus two-hypotenuse comparison and the adjacent power-sum examples. The diagram statement is an exact marked graph comparison. The arithmetic statement extends the one-extra-term pattern to a fixed arbitrary excess width.

## 1. One staircase, two ways to locate the new cells

Let \(T_n=\{(i,j)\in\mathbb Z_{\ge0}^2:i+j\le n-1\}\) with edge adjacency between cells sharing a side. Inside \(T_{n+2}\), either keep \(T_n\) at the origin, or place \(T_n+(1,1)\) one step in from each leg.

The first placement adds the two hypotenuse layers \(i+j=n,n+1\). The second adds the two axis legs, with their common corner counted once. Each added induced graph is literally the path on \(2n+3\) cells. For the shell, the cells at level \(n\) alternate with those at \(n+1\), with the latter at each endpoint of the path; the axes form the path through their common corner.

**But the paths are not the same marked attachment for \(n\ge2\).** Give each added cell weight equal to the number of edges it has into the old staircase, and index the added path from \(-n-1\) to \(n+1\) in either orientation. The two weight profiles are:

- Legs: weight one at each of \(\pm1,\ldots,\pm n\), zero elsewhere.
- Shell: endpoints \(-n,n\) of the progression \(-n,-n+2,\ldots,n\) have weight one, interior progression points have weight two, and all others have weight zero.

Both total weights are \(2n\), and the first centered moments vanish by reversal. The second moment of the legs minus that of the shell equals \(n(n-1)\), by summing the two square progressions. There is also a **pure parity read**: sum the weights with alternating signs starting with \(+\) at the first path endpoint. The shell gives \(-2n\) (all contact weight is at odd path positions); the legs give 0 for even \(n\), \(-2\) for odd \(n\). Reversal does not change either test because the path has odd order. So both growing moves add the same cells *as a path*, even the same number of contacts, yet differ as soon as the contacts are marked. This is a precise odd/even diagnostic rather than an identification of the two graphs or their compositions.

## 2. One extra summand: the exact known boundary

The two displayed families are precisely the degree-one and degree-two solutions from Dostor's problem. [Felten and Müller-Stach, Theorem 1](https://doi.org/10.4171/EM/284) prove that the same consecutive pattern, with exactly one extra term on the left, has **no** positive-integer solution at any exponent at least three. Their proof pairs terms about the last left term, bounds the real root near its leading center and uses 2-adic valuations in the remaining range; comparing the first few solutions of the degree-one and degree-two patterns cannot justify extrapolating them.

For illustration, the requested unbalanced counts are possible if the numbers are not forced to be consecutive:
\[
1^3+5^3+9^3=7^3+8^3=855,\qquad
2^4+3^4+5^4+12^4=4^4+9^4+11^4=21458.
\]
These give homothetic families by common scaling, not new primitive families.

## 3. Fixed excess width: the quadratic railway no longer persists

**Theorem.** Fix exponent \(k\ge2\) and excess width \(d\ge1\). Apart from \((k,d)=(2,1)\), there are only finitely many positive consecutive identities with \(m+d\) powers on the left and the next \(m\) on the right. The same finiteness holds for a fixed positive integer common difference of the underlying arithmetic progression. Here \(m\ge1\) varies. This is a finiteness theorem at fixed \(k,d\), not a uniform exclusion as either parameter grows.

Let \(x\) be the center of the entire \(2m+d\)-term window. The central \(d\) terms lie on the left. They have offsets \(u=-(d-1)/2,\ldots,(d-1)/2\), in unit steps; the other offsets are opposite pairs \(\pm h\), with \(h=(d+1)/2,\ldots,(d+2m-1)/2\). Put \(M=m(m+d)\). The power equation is
\[
\sum_u(x+u)^k=\sum_h\big[(x+h)^k-(x-h)^k\big].
\]
In the first sum only even degrees of the offsets survive; in the second only odd degrees survive. In particular
\[
\sum_u u^2=d(d^2-1)/12,\quad
\sum_h h=M/2,\quad
\sum_h h^3=M(2M+d^2-1)/8,\quad
\sum_h h^5=M^3/6+O_d(M^{5/2}).
\]
The cubic sum follows by expanding about the mean \((m+d)/2\); the fifth-sum leading term follows by fixed-shift summation or integral comparison.

For \(k=1\) the center is exactly \(M/d\) whenever that is an allowed half-integral position. For \(k=2\) the equation is \(x^2-(2M/d)x+(d^2-1)/12=0\). If \(d=1\), the positive center is \(2m(m+1)\), giving starting terms \(m(2m+1)\). If \(d>1\), an integer-step solution has \(X=2x\) a positive integer and satisfies \(3dX^2-12MX+d(d^2-1)=0\). Thus \(X\) divides the fixed integer \(d(d^2-1)\), which already bounds \(m\).

For completeness the real positive balance center for fixed \(k,d\), at large \(m\), satisfies
\[
x=\frac{kM}{d}+c+\frac{q}{M}+O_{k,d}(M^{-3/2}),\qquad c=\frac{d(k-1)(k-2)}{12k},
\]
where
\[
q=-\frac{d(k-1)(d^2-1)}{12k}
-\frac{d^3(k-1)(k-2)(4k^2-8k-2)}{360k^3}.
\]
In particular \(q<0\) for all \(k\ge3\), and for \(k=2\) exactly when \(d>1\).

To derive the expansion, divide the power equation by \(dx^{k-1}\) and expand about \(x=kM/d+y\) for bounded \(y\). The right-hand terms through order \(M^{-1}\) are \(kM/d\), the cubic-offset term, the fifth-offset leading term; moving the central second moment to the right supplies its negative \(x^{-1}\) term. Explicitly write \(A=k/d\),
\[
x=AM+\frac{\binom k3\,M(2M+d^2-1)}{4d x^2}+
\frac{\binom k5\,M^3}{3d x^4}
-\frac{\binom k2(d^2-1)}{12x}+O_{k,d}(M^{-3/2}).
\]
The binomial terms with index beyond \(k\) are zero. Compare the constant terms to get \(c\); the \(M^{-1}\) coefficient gives
\[
q=\frac{\binom k3(d^2-1)}{4dA^2}
-\frac{2c^2}{A}+\frac{\binom k5}{3dA^4}-\frac{\binom k2(d^2-1)}{12A},
\]
which equals the displayed expression. To justify the branch, the normalized equation at \(x=AM+c\pm1\) has opposite signs for large \(M\). On the positive-window domain the left-to-right ratio of the original consecutive sums is strictly increasing in \(x\): its logarithmic derivative is the difference of two weighted means of \(k/(x+\text{offset})\), and every left offset is smaller than every right offset. Thus there is exactly one real positive-window root. In the bounded neighborhood of \(AM+c\), the normalized difference has derivative \(1+O_{k,d}(M^{-1})\), so substituting the expansion with \(q/M\) gives the stated error by the mean-value theorem.

For integer starts, \(x\) lies in the fixed lattice \((d-1)/2+\mathbb Z\). For a fixed positive integer step \(b\), divide all terms by \(b\): the center instead lies in \((d-1)/2+(1/b)\mathbb Z\). The leading rational center \(kM/d+c\) has a denominator bounded in terms of the fixed parameters. If it misses the required lattice its distance is bounded below by a positive constant. If it hits, the strict negative \(q/M\) shift places the actual center just below it, not at another lattice point. In either case no solution is possible for sufficiently large \(m\). The exceptional square family has \(q=0\) and its exact center already lies on the lattice for unit step.


### Rational spacings up to scaling

There is in fact no need to keep the common difference fixed. After dividing by the step, let \(y=2x\). All doubled offsets are integers. The cleared polynomial in \(y\) has integer coefficients and leading coefficient \(d\), since the paired terms cancel in degree \(k\). By the rational-root theorem, \(y\) has reduced denominator dividing \(d\), so \(x\in (1/(2d))\mathbb Z\) for any rational normalized center. Thus all rational step sizes are covered by the same fixed grid. In the nonexceptional cases only finitely many rational progression **shapes up to common scaling** can occur. This strengthens finiteness at a fixed step and does not claim finitely many absolute progressions when scaling is allowed.

## 4. Scope of the planar analogy

For orientation-only tournament growth, adding two vertices leaves parity unchanged but says nothing about the new attachment signs. Here the attachment moment or alternating read detects what the naked added path cannot. As a separate planar caution, \(K_5\) already violates the simple planar edge bound, while \(K_{3,3}\) passes that bound and violates the stronger bipartite planar bound. Neither comparison equates the marked staircase path to either obstruction. Likewise an odd cycle is the entire connected degree-two Moore case at its diameter, not an automatic construction of higher-degree or unit-distance examples. The surviving dictionary is to specify an observer (area, boundary path, signed attachments, or center moments) and test exactly what the growth operation preserves.
