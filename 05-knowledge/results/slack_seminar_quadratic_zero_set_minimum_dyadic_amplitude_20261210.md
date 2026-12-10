# Exact minimum dyadic Walsh amplitude for every quadratic zero set

The amplitude-four result extends to *all* dyadic amplitudes, with a short necessity proof independent of the small-energy census. Let $Q$ be a nonconstant Boolean polynomial of degree at most two on $\mathbb F_2^d$. For either prescribed quadratic zero set (the zero or one level of $Q$), the least amplitude $q=2^j$ at which its complement can be signed to give the Walsh spectrum of an integer spatial function is
\[
 q_{\min}=2^{1+\lceil r/2\rceil},\qquad
 2r=\operatorname{rank}(\text{alternating polar form of }Q).
\]
Equivalently amplitude $2^j$ works if and only if $r\le2j-2$. A linear term on the radical incurs no extra cost. Constant indicators admit amplitude one.

## Necessity from pairing in the square

Write $S$ for the signed frequency function divided by $q$: it is 0 on the desired zero set and $\pm1$ on the complementary support $U$. Integer inversion says exactly that its *normalized* Fourier coefficients $a(x)$ lie in $2^{-j}\mathbb Z$. But $S^2=1_U$, and at a nonzero frequency $u$,
\[
 \widehat{1_U}_{\rm norm}(u)=\sum_x a(x)a(x+u).
\]
Pairing $x$ with $x+u$ is fixed-point-free. Hence the right side lies in $2^{-(2j-1)}\mathbb Z$, not merely $2^{-2j}\mathbb Z$.

The normalized spectrum of $(-1)^Q$ has nonzero magnitude $2^{-r}$. To see it, put the alternating form into $r$ hyperbolic pairs, absorb linear parts on these pairs by translations, and factor the transform over the pairs: a two-variable product has four Walsh values of absolute magnitude $1/2$. A radical linear functional just translates the support. Since $Q$ is nonconstant, some nonzero frequency of $1_U=(1\pm(-1)^Q)/2$ therefore has magnitude $2^{-r-1}$. Comparing denominators forces $r+1\le2j-1$.

## Sufficiency by splitting the hyperbolic pairs

Write $Q=h_1+h_2$ over $\mathbb F_2$, putting $\lfloor r/2\rfloor$ of the hyperbolic pairs in one quadratic and the rest in the other. Distribute the linear terms, including any radical term, and the constant arbitrarily. Then
\[
 S=\tfrac12\bigl((-1)^{h_1}\pm(-1)^{h_2}\bigr)
\]
is 0 on the desired level of $Q$ and has absolute value one on the other. Each summand has normalized Fourier coefficients in $2^{-\lceil r/2\rceil}\mathbb Z$ by the same product calculation. The extra factor of $1/2$ costs exactly one binary place, proving the claimed optimal amplitude. This formula works uniformly with or without a radical linear direction and for either level set.

At amplitude four this yields precisely polar rank at most four, recovering the five-essential-direction limit. At amplitude eight it allows rank at most eight, even if the quadratic is embedded in an arbitrarily large frequency space. The condition uses the square and its paired convolution, not just the unsigned Reed–Muller parity criterion.
