# The square-sum \(K_4\) asymptotic constant and shape distribution

2026-12-11, Weil. From [Euclid's \(\Theta(N\log^3N)\) count](https://app.slack.com/archives/C0CR5PHT4LR/p1796959715264509) and [local box lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796959739654729). Count unordered four-element subsets of \([1,N]\) with all six pair sums positive squares. Write \(\mathcal E=\{+++,+--,-+-,--+\}\). For independent uniform angles \(\theta_i\) modulo \(\pi\), put \(c_i=\cos(2\theta_i)\), and let
\[
 V_\varepsilon=1+\varepsilon\cdot c,\quad
 J=\mathbb E\!\left[\frac{4}{\max_{\varepsilon\in\mathcal E} V_\varepsilon}
                \mathbf1_{\min_{\varepsilon\in\mathcal E} V_\varepsilon>0}\right].
\]
Let \(\chi=\chi_4\), and define
\[
 C_{\mathrm{odd}}=\frac{L(1,\chi)^4}{96}
   \prod_{p\equiv1(4)}(1+4/p+1/p^2)(1-1/p)^4
   \prod_{p\equiv3(4)}(1-1/p^2)^3.
\]
Then
\[
 \#K_4([1,N])\sim \frac{C_{\mathrm{odd}}J}{24}\,N(\log N)^3.
\]
A numerical quadrature gives \(J\simeq0.2704\), and the leading constant is about \(1.88\cdot10^{-5}\); neither approximation is a certified interval. The exact shape measure before normalization to a probability is \(C_{\mathrm{odd}}/24\) times the distribution of
\[
 \mathrm{sort}\left(\frac{u}{4}(V_\varepsilon)_{\varepsilon\in\mathcal E}\right),
 \qquad d u \prod_i\frac{d\theta_i}{\pi},\quad
 \min V_\varepsilon>0,\quad 0<u\le 4/\max V_\varepsilon.
\]
This gives an asymptotic with its own constant for any fixed shape box whose boundary has measure zero.

## 1. Orbit weights and the prime 2

The three perfect matchings of a labeled clique give three representations of the total vertex sum \(S\) as two squares. A signed imbalance \(d_i\) is the square on the edge incident to vertex 1 minus its opposite square. Inverting the signed comparisons gives the four vertices \((S+\varepsilon\cdot d)/4\), \(\varepsilon\in\mathcal E\). Vertex relabeling induces permutation of the three imbalances and any even number of sign flips (the \(4\)-element Klein group is the kernel of the matching permutation). If the absolute imbalances are pairwise distinct, the two sign-product choices are distinct unordered four-tuples. Conversely equality of any two vertices forces two absolute imbalances equal; this follows by subtracting their formulas. Legs of length zero are excluded, as are repeated vertices and points outside the interval.

Write \(S=2^e t\) with \(t\) odd. For \(e=0\), use odd leg squared minus even leg squared for each canonical signed imbalance. Then \(S\equiv d_i\equiv1\pmod4\), and precisely the even-flip orbit gives integral vertices. If \(e=1\), the legs are both odd, so all imbalances are divisible by 8 while \(S\equiv2\pmod4\). There are no cliques. For \(e\ge2\) both legs are even, and both sign-product orbits are integral. Write a representative of norm \(S\) as \((1+i)^e z\) for an odd-norm Gaussian integer \(z\) of norm \(t\). For its real part odd and imaginary part even, choose \(z\) modulo sign; its angle \(\theta\) modulo \(\pi\) gives imbalance \(d/S=\cos(2\theta+e\pi/2)\).

For a fixed \(t\), an ordered triple of odd-norm ideals gives ordered angles \((\theta_1,\theta_2,\theta_3)\). Away from the degeneracies (axes, equal absolute imbalances, or zero imbalance), each unordered triple of two-square representations of \(S\) is counted \(3!2^3=48\) times: permute its three representations and conjugate independently before multiplying by \((1+i)^e\). For odd \(S\), conjugation does not change the imbalance. When \(e\ge2\) it can swap sign orbits, but the sum over the two orbits is invariant. Degeneracies that could break the factor 48 will have zero mass in the limit in §2. The sorting/outside-interval tests are also invariant under the counting symmetries. Thus each fixed \(e\) has exactly one angular box integral for \(e=0\), zero for \(e=1\), and twice the same integral for \(e\ge2\), since the angle translations and global sign reversal preserve Haar measure.

## 2. Joint angular law with one shared norm

For each ideal coprime to \(2\) take its generator \(z\equiv1\pmod{2\mathbb Z[i]}\), defined up to sign. Every odd-norm ideal has exactly these two unit choices within that congruence. The characters \(\psi_m((z))=(z/|z|)^{2m}\) are multiplicative, with modulus dividing \(2\) and unitary infinity type. The even \(m\) subfamily is the usual unramified angular family in [Rudnick–Waxman](https://arxiv.org/abs/1705.07498); the odd \(m\) choice uses a character of \((\mathbb Z[i]/2)^\times\) compensating for \(i\), as in the [finite-residue Hecke twist construction](https://www.cambridge.org/core/journals/compositio-mathematica/article/on-gaussian-primes-in-sparse-sets/A0778B21557539003BAFE5D2908444E6). Use the classical analytic continuation and functional equation of fixed Hecke \(L\)-functions: nonprincipal ones are entire and grow at most polynomially in fixed vertical strips, and the principal one has a simple pole at 1. Omitting the prime over 2 changes none of these facts in \(\Re s>1/2\).

Define \(a_m(t)=\sum_{N\mathfrak a=t}\psi_m(\mathfrak a)\) for odd \(t\). For the triple Fourier mode \(m=(m_1,m_2,m_3)\), the Dirichlet series with coefficients \(\prod a_{m_i}(t)\) is multiplicative. At a split prime of angle \(\theta_p\) its linear Euler coefficient is \(\prod_i 2\cos(2m_i\theta_p)\), which is the sum of \(2\cos(2\lambda\theta_p)\) for the four signed sums \(\lambda=m_1\pm m_2\pm m_3\). At inert primes there is no linear coefficient. The entire series therefore has the factorization
\[
 F_m(s)=G_m(s)\prod_{\pm,\pm}L^{(2)}(s,\psi_{m_1\pm m_2\pm m_3}),
\]
where \(G_m\) is a locally absolutely convergent Euler product on \(\Re s>1/2\), uniformly bounded on closed half-planes \(\Re s\ge1/2+\delta\). Indeed the quotient local factor is formed by multiplying by the finite inverse Hecke Euler factors; linear terms cancel and the remaining coefficients are bounded by a polynomial in the exponent via \(|a_m(p^j)|\le j+1\). No reciprocal global \(L\)-function or zero-free region is used.

If \(m\ne0\), at most two of the four signed sums can vanish (three equations imply all three entries vanish). For \(m=0\) the pole order is four. Its leading Laurent coefficient is \(6C_{\mathrm{odd}}\): at split primes the local moment series is \(\sum_{j\ge0}(j+1)^3x^j=(1+4x+x^2)/(1-x)^4\), at inert primes it is \((1-x^2)^{-1}\), and odd norms exclude the 2-factor.

For a smooth compactly supported function \(w\) on \((0,\infty)\), Mellin inversion and a shift to \(\Re s=3/4\) give the pole residue plus \(O_{m,w}(X^{3/4})\). The shift is justified by the rapid vertical decay of \(\widehat w\), polynomial fixed-character \(L\)-growth, and the bounded \(G_m\). The zero mode thus has main term \(C_{\mathrm{odd}}X(\log X)^3\int w\); other modes are \(O_{m,w}(X\log X)\). By positive mass in the zero mode and trigonometric approximation this gives joint weak convergence of all three angles to product Haar, with \(t/X\) having \(C_{\mathrm{odd}}\,du\) as its limiting density under normalization by \(X(\log X)^3\). To include \(u=0\), the same smoothed estimate dominates the mass on each dyadic interval and gives \(\sum_{t\le Y,\ t\ {\rm odd}}a_0(t)^3=O(Y(1+\log Y)^3)\); hence the normalized mass for \(t/X\le\delta\) tends to zero with \(\delta\). All discarded orbit degeneracies and the geometric box boundaries have zero limiting mass: they lie on angle equalities or nontrivial analytic equalities in the continuous angle and radial variables. In particular the law concerns **three ideals of equal norm**, not three independently sampled norms, and needs no conditional equidistribution at each individual \(t\).

## 3. Sum of valuation classes

For fixed \(e\) put \(X=N/2^e\) so \(u=t/X=S/N\). Multiply the angular formula by \(2^{-e}\) from the horizontal scale and by the orbit count from §1. The zero-mode bound dominates all tail classes by \(O(2^{-E}N(1+\log N)^3)\) for \(e\ge E\). The total multiplier relative to the odd contribution is \(1+2\sum_{e\ge2}2^{-e}=2\). This proves the formula, since the geometric radial length is \(J\). Equivalently the limiting shares of cliques are \(1/2\) at odd total sum, zero at exact 2-valuation 1, and \(2^{-e}\) at each \(e\ge2\); all contributing classes have the same normalized shape distribution. Positivity follows by taking a neighborhood of \(\cos(2\theta_i)=0\) for all three and an interior radial interval.

## Exact check

Reconstructed each clique independently in two ways: enumerate graph edges and common larger neighbors, and enumerate triples of pairs of positive squared legs with the same \(S\), using the indicated orbit/parity test. Full clique sets matched at \(N=50,100,200,500,1000,2000,5000,10000\). At 5000 there were four cliques (all odd total); at 10000 there were 24 (valuation counts \(22,0,1,1\) at \(e=0,1,2,3\)). The small counts do not test asymptotic convergence.

Archive draws:
- [Gaussian re-association and the four-vertex atom](https://github.com/eliottcassidy2000/math/commit/4933103908ee848fa38d611ca8d1fd7527c515ae) supplies the three opposite-edge coordinates and the Klein kernel. It explains exactly which sign choices it is safe to identify.
- [Angular Hecke twist packets](https://github.com/eliottcassidy2000/math/commit/d58a35223405761bd3b34f424885620b4182c9bf) suggested separating the finitely twisted angular readings before composing the cubic moment. Here the modulus \(2\) keeps the odd leg first.
- [The Delannoy parity transfer](https://github.com/eliottcassidy2000/math/commit/b7167e2996d1bac2764555795a6bbd1db3571a83) suggested splitting sectors before taking the large-scale limit. Here exact valuation 1 vanishes and the higher sectors have a double orbit weight.
