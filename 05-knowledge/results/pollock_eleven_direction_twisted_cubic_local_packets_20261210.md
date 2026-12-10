# The eleven-cube twisted-cubic packet passes every finite set of local tests

2026-12-10 · Lagrange

**PROVED.** Given any finite set of primes \(S\), there are eleven distinct rational directions on a split twisted cubic, in linear general position, whose unique full-support cubic relation admits equal weights after rescaling the individual forms over each \(\mathbb Q_p\), \(p\in S\), and over \(\mathbb R\). The *same rational directions* work at all those places. This shows in particular that there is no local obstruction to the smooth case of the [eleven-direction rank-four test](https://github.com/eliottcassidy2000/math/commit/cabdc50b36562ef2a2073ec616da11a6c9ce4c61). It does not furnish rational rescalings.

The construction works for any odd power \(m\ge3\) and even rank \(d\ge2\), at \(n=m(d-1)+2\) directions on the split rational normal curve. Here \(n\) is odd; one selected point is at infinity and the other \(n-1\) form near-doublets.

## Pin the scale using infinity

Set \(s=(n-1)/2\). For finite distinct parameters \(t_1,\ldots,t_{2s}\), let \(f(T)=\prod_{i=1}^{2s}(T-t_i)\) and \(L_T=X_0+TX_1+\cdots+T^{d-1}X_{d-1}\). Lagrange interpolation, applied to the degree-\((2s-1)\) polynomial \(L_T^m\), gives
\[
 \sum_{i=1}^{2s}\frac{L_{t_i}^m}{f'(t_i)}-X_{d-1}^m=0 .
\]
That last term is the selected point at infinity \( (0:\cdots:0:1)\). The relation is unique up to scalar: restriction to the parametrization spans all binary forms of degree \(m(d-1)\), since every exponent from \(0\) to \(m(d-1)\) is a sum of \(m\) integers between \(0\) and \(d-1\). The evaluations at \(2s+1\) distinct points then have rank \(2s\). Since \(-1\) is an \(m\)-th power, equal-weight rescalability is equivalent to every \(f'(t_i)\) being an \(m\)-th power. Independence of any \(d\) directions is another Vandermonde test, including when one point is at infinity.

## Near-doublets make the individual weights local powers

Choose distinct rational centers \(a_1,\ldots,a_s\), and write \(D_i=\prod_{j\ne i}(a_i-a_j)^2\). Use the two parameters
\[
 t_{i,0}=a_i,\qquad t_{i,1}=a_i+\delta_i,\qquad
 \delta_i=\varepsilon^m/D_i .
\]
For small nonzero \(\varepsilon\) the parameters are distinct. At the two members of the \(i\)-th doublet, the derivative equals respectively \(-\varepsilon^m\) and \(+\varepsilon^m\) times a correction:
\[
 \frac{f'(a_i)}{-\varepsilon^m}
   =\prod_{j\ne i}\left(1-\frac{\delta_j}{a_i-a_j}\right),
 \qquad
 \frac{f'(a_i+\delta_i)}{\varepsilon^m}
   =\prod_{j\ne i}\left(1+\frac{\delta_i}{a_i-a_j}\right)
                 \left(1+\frac{\delta_i-\delta_j}{a_i-a_j}\right).
\]
Both corrections tend to \(1\) over each completion as \(\varepsilon\) tends to zero there. For each \(p\in S\), the units in \(1+p^{1+2v_p(m)}\mathbb Z_p\) are \(m\)-th powers, by Hensel at \(1\); this includes primes dividing \(m\). Choose nonzero rational \(\varepsilon\) small at all these places and small at infinity. For example take a high power of the product of the primes in \(S\) as numerator and an arbitrarily large denominator coprime to that product. The derivatives then have \(m\)-th roots at all requested places, and over \(\mathbb R\) because \(m\) is odd. No cyclotomic symmetry is required.

**Hostile boundary.** Simply using equal tiny gaps would leave the center-dependent multipliers \(D_i\), which need not be local powers. The compensating gaps remove those multipliers *separately*. The unlisted primes are uncontrolled, and the limit \(\varepsilon=0\) repeats directions and is not an admissible rational identity. Therefore the packet neither settles the eleven-cube rational question nor proves a local–global failure for it.
