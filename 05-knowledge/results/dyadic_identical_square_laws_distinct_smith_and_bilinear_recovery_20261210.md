# Identical dyadic square laws can hide exponentially many Smith profiles

2026-12-10. Follows [the dyadic square energy exception](mixed_power_fourier_clocks_and_dyadic_square_exception_20261210.md) and Gauss's two signed high-band marks. Even keeping every *signed* band of the value law is sometimes insufficient to reconstruct the integral lattice. A single joint comparison, at the same scales, removes this ambiguity exactly.

## A whole interval of blind conductors

For \(Q_{\mathbf v}(X)=\sum_{i=1}^n 2^{v_i}X_i^2\), suppose the occupied valuation set is exactly \(\{0,\ldots,L\}\), and \(V=\sum_i v_i\). Then the entire distribution on \(\mathbf Z_2\) depends only on \(n,L,V\). Conversely it determines these three parameters within this family. It need not determine the valuations with multiplicity.

For an odd numerator \(u\) at conductor \(m\), each occupied \(v=m-1\) forces a factor zero. Therefore the first \(L+1\) primitive bands vanish. Above them all scalar conductors \(j=m-v_i\) are at least 2. A single rail has normalized phase \(\zeta_8^{\epsilon(u)}\) when \(j\) is even, and \(\zeta_8^u\) when \(j\) is odd, where \(\epsilon(u)=1\) for \(u\equiv1\bmod4\) and \(-1\) for \(u\equiv3\bmod4\). This follows at \(j=2,3\) from the exact integrals \((1+i^u)/2\) and \(\zeta_8^u/2\), and thereafter by the two-conductor recurrence. Its magnitude is \(2^{(1-j)/2}\). Thus the total magnitude is \(2^{(n(1-m)+V)/2}\), and its phase is
\[
\zeta_8^{\,n\epsilon(u)+N_{\rm odd}(m)(u-\epsilon(u))},
\quad N_{\rm odd}(m)\equiv nm-V\bmod 2.
\]
Here \(u-\epsilon(u)\) is divisible by 4. All coefficients therefore depend only on \((n,L,V)\). They determine the law by Fourier inversion on every finite quotient. The initial run of zero bands gives \(L\), and the slope and intercept of the subsequent log magnitudes give \(n,V\).

The two rank-five profiles \((0,0,1,2,2)\) and \((0,1,1,1,2)\) furnish an explicit collision. The corresponding diagonal bilinear lattices have different Smith invariants, so the forms cannot be related by an integral unimodular change of coordinates. The same full value law hides exponentially many profiles: use all \(2h\) rails with valuations \(0,\ldots,2h-1\) once each, and duplicate \(h\) of the valuations. There are \(\binom{2h}{h}\) distinct Smith profiles with \(n=3h\), and only \(O(h^2)\) possible values of \(V\). Some single value law occurs at least \(c\,4^h/h^{5/2}\) times for an absolute positive \(c\).

## One joint comparison recovers Smith

For an integral matrix \(A\) over \(\mathbf Z_p\), write \(B_A(X,Y)=X^{\!T}AY\) and take independent Haar vectors, of the matching respective sizes. If the finite Smith exponents are \(v_i\), orthogonality at conductor \(m\) gives, at any primitive numerator \(u\),
\[
\mathbb E\exp(2\pi i u B_A(X,Y)/p^m)
 =\mathbb P(A^T X=0\bmod p^m)
 =p^{-\sum_i(m-v_i)_+}.
\]
The first equality integrates out \(Y\); the second uses the unimodular coordinate changes of Smith form. Writing \(s_m\) for minus the base-\(p\) logarithm, \(s_0=0\), the difference \(s_{m+1}-s_m\) counts \(v_i\le m\); the second difference gives each multiplicity (take \(s_{-1}=0\) for \(m=0\)). The rank comes from the eventual slope, and zero directions follow when dimensions are known. For a square law at 2 this comparison is available as the integral divided difference \((Q(X+Y)-Q(X)-Q(Y))/2\), taken before reduction, not as division by 2 in the residue ring. For the explicit collision at conductor 1 it already distinguishes \(1/4\) from \(1/2\).

At odd \(p\), diagonal square laws already recover the Smith profile by the *energy*: for a unit scalar primitive quadratic character sum of modulus \(p^j\), squared normalized magnitude is \(p^{-j}\). Indeed in the squared sum the invertible change \((x,y)\mapsto(x-y,x+y)\) gives a product, and orthogonality leaves only the zero class in one coordinate. Shifting by coefficient valuations and multiplying gives squared magnitude \(p^{-s_m}\). The dyadic failure is precisely that neither the same change of variables nor division by two is invertible on the special fibre. Retaining the bilinear comparison reads the missing integral information without inventing it from the individual values.
