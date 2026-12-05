# The half-radius tiling sphere, two axes, and the exact -2 quadratic clock

## Chord geometry and the two complementary axes

Use the [unit-distance tiling embedding](https://github.com/eliottcassidy2000/math/commit/230329b49ae8debfa14540857d4417212ed9cd0e), \(x_t=(-1)^t/(2\sqrt m)\), \(m=\binom{n-1}{2}\). For two tilings at Hamming distance \(h\), the central angle \(2\theta\) on the radius-\(1/2\) sphere satisfies
\[
\|x_t-x_u\|^2=h/m=\sin^2\theta,\qquad
\cos^2\theta=1-h/m,\qquad \tan^2\theta=h/(m-h).
\]
Here \(\theta\in[0,\pi/2]\), with the tangent pole when \(h=m\). For a metagraph unit displacement (the antipodal vector) its angle with the reflection-fixed subspace obeys the same energy formulas with \(h=2a\), where \(a\) is the number of disagreeing reflected pairs. There are \(F=\lfloor(n-1)/2\rfloor\) fixed chords, so its actual mirror register allows just even \(h\) between zero and \(m-F\), inclusive. Axis swap sends the normalized energy \(x=h/m\) to \(1-x\); it is not a symmetry of this restricted register in general. A blue line is the pure fixed-axis case \(x=0\).

Rational energy is weaker than rational coordinates. For \(0<h<m\), \(\tan\theta\) is rational exactly when \(h\) and \(m-h\) have the same squarefree part \(d\), so \(h=da^2,\ m-h=db^2\) for positive integers \(a,b\). Both trigonometric coordinates are rational iff also \(a^2+b^2\) is a square (equivalently \(m/d\) is a square). Thus the tangent records a rational slope, not the overall scale. The midpoint energy \(1/2\) is the smallest clean counterexample: slope one, two irrational trigonometric coordinates.

## Half-integer hypotenuse and Fourier as literal fractions

For a primitive integer triangle with odd leg \(a\), even leg \(b\), and hypotenuse \(c\), simultaneously halving gives \(a/2,c/2\) strictly half-integral and \(b/2\) even integral. Halving only the hypotenuse while keeping both legs integral cannot produce a strictly half-integral hypotenuse (multiply the equation by four). In the old odd-leg branch \(b=c-1\), \(t=\tan(\theta/2)=a/(b+c)=1/a\), with \(\cos\theta=b/c,\sin\theta=a/c\). The half-lattice examples \((7/2,12,25/2)\) and \((21/2,110,221/2)\) therefore have half-angle slopes \(1/7,1/21\). This is an exact division by three on the slope, not on the angle. Compare the [primitive Pythagorean phase work](https://github.com/eliottcassidy2000/math/commit/9e1618583ba32bdf2f7f8d88e3b480a6f21b5cf7).

For any rational half-angle slope \(t\),
\[
e^{i\theta}=\frac{1+it}{1-it},\quad
\cos\theta=\frac{1-t^2}{1+t^2},\quad
\sin\theta=\frac{2t}{1+t^2}.
\]
Thus every Fourier harmonic is literally the corresponding power of a rational complex fraction; tangent is the imaginary coordinate divided by the real one, or \(2t/(1-t^2)\). Tangent is not an ordinary integrable periodic Fourier function. Its Abel expression away from poles is
\[
\tan\theta=\lim_{\rho\uparrow1}2\sum_{k\ge1}(-1)^{k-1}\rho^k\sin(2k\theta)
=\lim_{\rho\uparrow1}\frac{2\rho\sin(2\theta)}{1+2\rho\cos(2\theta)+\rho^2},
\]
direct from a convergent geometric series. If the harmonic is given by a nondegenerate primitive phase \((b+ia)/c\), its square has reduced denominator \(c^2\): a prime dividing odd \(c\) cannot divide both \(b^2-a^2\) and \(2ab\) without dividing both legs. Thus repeated doubling can grow the rational height by repeated squaring even while the Euclidean norm remains one.

## The dynamical shadow and exact fixed-board survival

Angle doubling sends \(x=\sin^2\theta\) to \(4x(1-x)\). In the coordinate \(z=2-4x=2\cos2\theta\) this is exactly \(z\mapsto z^2-2\). More intrinsically, on a complex slice of the half-radius sphere, \(X=e^{2i\theta}/2\); put \(w=2X\) and project to \(w+w^{-1}=4\Re X\). Squaring \(w\) gives the quadratic map downstairs. The escape interval is exact: for any complex \(z\), solve \(z=w+w^{-1}\). On the real interval \([-2,2]\) the lifts lie on the unit circle and its iterates remain bounded. Off that interval one lift has modulus greater than one and \(w^{2^j}+w^{-2^j}\) escapes. See [Milnor's interval example](https://zr9558.com/wp-content/uploads/2013/11/dynamics-in-one-complex-variable-milnor.pdf#page=33). This is the Julia and filled Julia set of the parameter \(-2\), not a model of the entire Mandelbrot parameter set. The projection folds axis swap \(x\mapsto1-x\) into \(z\mapsto-z\), which the quadratic intentionally forgets. The corresponding critical orbit \(0\to-2\to2\) appeared in our [integer feeder classification](https://github.com/eliottcassidy2000/math/commit/af85a77dab66f3252f42291ca722d0fba4fd4b7f).

If \(x=a/b\) in lowest terms, the next denominator is exactly \(b^2/\gcd(b^2,4)\), since \(a(b-a)\) is coprime to \(b\). Odd prime valuations double; the 2-valuation \(e\) becomes \(\max(2e-2,0)\). Hence indefinite retention on **any fixed rational grid** requires the starting energy to be one of \(0,1,1/2,1/4,3/4\); these are all sufficient on a grid whose denominator is divisible by their denominators and the denominators of their subsequent iterates. The half-mark goes \(1/2\to1\to0\); the quarter goes \(1/4\to3/4\to3/4\). A rational energy can therefore stay bounded in real value and nevertheless escape every fixed-denominator chart.

For the mirror register, \(1\) cannot occur because at least one chord is fixed; hence the half-mark is not indefinitely admissible. The quarter marks require \(8\mid m\) because \(h\) must be even. Conversely when \(8\mid m\) for \(n\ge3\), the first such order is 17 and \(F\le m/4\), so both quarter marks are in the allowed mirror range. Since \(m=(n-1)(n-2)/2\), the exact nonzero survivor criterion is \(n\equiv1,2\bmod16,\ n\ge17\). At \(n=17\), \(m=120\) and the allowed mismatch counts \(a=h/2\) are 15 and 45 on these two marks. This is an exact classification of the *angular statistic's shadow*, not a canonical physical tiling update or a Collatz convergence argument.
