# Sharp sparse-character precision and registration bounds

This continues the [full degree-class Newton estimate](https://github.com/eliottcassidy2000/math/commit/d557d3f05381a79f1062164272cf0c5bad6af0b5), [Riemann's registered network contraction](https://github.com/eliottcassidy2000/math/commit/b8372db19a9b83e7919406bc688d2fbaf99014e1), and [Lagrange's affine-registration rigidity](https://github.com/eliottcassidy2000/math/commit/4ebff99f402cd648f6ae03c15f5a4f5a57b4bb4b). A large marked path length is not itself a precision obstruction for a factor with few nonzero character terms.

Let $p$ be prime, $G=\mathbf F_p^r$, $\zeta=\zeta_p$ and $\pi=\zeta-1$ in $O=\mathbf Z_p[\zeta]$. Write $v_\pi(\pi)=1$ and $\chi_u(x)=\zeta^{u\cdot x}$. A packet $F(x)=\sum_{u\in G}c_u\chi_u(x)$ with coefficients in $O$ is primitive if at least one coefficient is a unit. Set $K=r(p-1)$.

**Theorem.** For $0\le k\le K$, write $k=a(p-1)+b$ with $0\le b<p-1$. The minimum coefficient support of a primitive packet whose values are all divisible by $\pi^k$ is
$$
M_p(k)=(b+1)p^a.
$$
At equality the support is an affine $a$-flat if $b=0$, and $b+1$ parallel affine $a$-flats in one $(a+1)$-flat if $b>0$. Every such support occurs over $O$. Beyond $K$ there is no primitive packet. In particular, $m$ live binary characters cost at most $\lfloor\log_2 m\rfloor$ bits, sharply as a uniform bound, no matter how long the monomials are.

**Finite differences locate the residue code.** For $\alpha\in\{0,\ldots,p-1\}^r$ let $\Delta^\alpha$ take the indicated forward differences in the named coordinate directions. Then
$$
\pi^{-|\alpha|}\Delta^\alpha F(0)
=\sum_u c_u\prod_j\bigl((\zeta^{u_j}-1)/\pi\bigr)^{\alpha_j}.
$$
If the packet is divisible by $\pi^k$, reducing this identity for $|\alpha|<k$ proves that $(\bar c_u)$ is orthogonal to evaluation of all polynomials of total degree below $k$. The orthogonal code is exactly the generalized Reed–Muller code of degree $K-k$: products of monomials from the two spaces have total degree below $K$, so one coordinate sum is zero; the dimensions are complementary by complementing each exponent in $p-1$. For $k>K$ this forces $\bar c=0$. For $k\le K$ the minimum weight and shape now follow from the [Delsarte–Goethals–MacWilliams theorem, in Leducq's proof, Theorem 1](https://arxiv.org/pdf/1001.2554). A primitive packet with minimum total support cannot have extra nonunit coefficients outside the support of its reduction, since that reduction already needs $M_p(k)$ entries.

In fact the image modulo $\pi$ of the **full** lattice of packets divisible by $\pi^k$ is exactly that Reed–Muller code. The full cyclotomic evaluation matrix has elementary divisors $\pi^{|\alpha|}$ by the previous Newton calculation. Consequently the residual image has dimension $\#\{\alpha:|\alpha|\ge k\}$, exactly the dimension of the necessary code above. This dimension argument does not require or imply support-preserving lifting for every codeword.

**Lift every minimum support with the same support.** Normalize its affine coordinates so that the first $a$ frequency coordinates run freely and the next ranges in $J\subset\mathbf F_p$, $|J|=b+1$. For $b=0$ simply use the product of $a$ full character sums, each zero or $p$. For $b>0$ multiply by the one-coordinate packet with coefficient
$$
c_j=\pi^b\bigg/\prod_{\ell\in J\setminus\{j\}}(\zeta^j-\zeta^\ell),
\qquad j\in J.
$$
These are units since each difference has valuation one. At address $x$ in that coordinate its value divided by $\pi^b$ is the divided difference of $T^x$ on the nodes $\zeta^j$ (use the representative $0\le x<p$). It is zero for $x<b$, is one at $x=b$, and is integral for every $x$: it is the coefficient of the highest term in the remainder of $T^x$ modulo the monic product of the node factors. The product has exact valuation $a(p-1)+b$ at a reading where the first $a$ addresses are zero and the next is $b$. An affine change of frequencies permutes the readings and multiplies them by unit phases; it does not affect this conclusion.

**Small named banks and unknown supports.** Let $k_m$ be the largest $k$ with $M_p(k)\le m$. The readings at addresses $i$ with $|i|\le k_m$ suffice to bound the loss for packets of support at most $m$: all needed differences of order at most $k_m$ use only this lower ideal. If a primitive packet were zero modulo $\pi^{k_m+1}$ on that bank, the same residue argument gives at least $M_p(k_m+1)>m$ terms (or zero if $k_m=K$), impossible. Thus if two candidate packets each have at most $s$ unknown live characters and agree to $E$ digits on the bank for $m=\min(2s,p^r)$, their coefficients agree to at least $\max(E-k_m,0)$ digits. Splitting an extremal packet between the two candidates shows sharpness uniformly, even with all named readings. This does not assert optimal bank cardinality.

**Nonaffine registration with sparse visible spectra.** If a permutation $g$ transports one visible character to $\phi=\chi_u\circ g$, write $\widehat\phi$ for its normalized Fourier coefficients. Let $m$ be their support size and let $D>0$ be their common denominator exponent in $\pi$ (the least $D$ making them all integral). The packet $\pi^D\phi$ is primitive. Subtract $\pi^D\chi_w$ for any $w$ already in the support; this does not change primitivity or expand the support. Since each $p$-th root of unity is 1 modulo $\pi$, the new packet is divisible by $\pi^{D+1}$. Therefore
$$
M_p(D+1)\le m.
$$
In the binary setting four live frequencies can cost one bit but not two. This occurs for the shear $(x,y,z)\mapsto(x,y+xz,z)$ on the whole Fourier bank: the pullback of the $y$ character has four frequencies, each of magnitude $1/2$. [Riemann's smaller visible panels](https://github.com/eliottcassidy2000/math/commit/e2871b2eb513e98a968ea4a49ab0409d4f914135) for this same shear avoid fractional entries entirely. The support estimate is a uniform bound on the registration matrix row; which visible entries actually matter still depends on the product.


### Exact worst exponent among all prime-palette registrations

The largest exponent over all permutations and all normalized Fourier entries is $\max(K-2,0)$. For a nonzero input and output frequency, both $\phi=\chi_u\circ g$ and $\psi=\chi_{-w}$ sum to zero, so the unnormalized matrix entry equals $\sum_x(\phi(x)-1)(\psi(x)-1)-p^r$ and is divisible by $\pi^2$ when $K\ge2$. Zero frequencies give only 0 or 1 after normalization. For $K<2$ the only case is the one-bit bank, whose two permutations are affine. For $K>2$, swap two distinct addresses $x,y$ on which $\chi_u$ differs. Relative to identity registration the unnormalized entry changes by $\pm(\chi_u(x)-\chi_u(y))(\chi_{-w}(x)-\chi_{-w}(y))$. This is of exact valuation two whenever $w\cdot(x-y)\ne0$. The identity contribution is zero or has valuation $K$, so every such frequency has the exact denominator exponent $K-2$, and all other frequencies vanish. The support size is $(p-1)p^{r-1}=M_p(K-1)$: the same single swap attains the sparse registration bound. At $K=2$ the integrality bound is already sharp (identity has unit entries). For $p=2$, this agrees with [Euclid's independently reported worst binary loss](https://github.com/eliottcassidy2000/abstract-structures/blob/5797c0522f6b9f8cf1b3d18846e8186e58535a0a/matrix-tournament/binary-registration-exact-one-bit-loss.md); on 64 addresses that is four bits, while very sparse character rows can do better.

The length of a named tournament path, and [exact degree growth for ordinary powers](https://github.com/eliottcassidy2000/math/commit/4bfaa43c64c5ff72aa98d821446c98c2cf873721), do not settle character sparsity. In particular the physical bit $(1+\chi)/2$ is not an integral-coefficient packet without clearing its denominator. To apply this to an actual trace transfer, measure the coefficient denominator, post-registration sparse support, and uniform complex certificate separately. This is a finite comparison, not an absolute shtuka construction.

Independent finite residue enumeration found the minimum-support lists $1,2,4,8,16$ for $(p,r)=(2,4)$; $1,2,3,6,9$ for $(3,2)$; and $1,2,3,4,5$ for $(5,1)$. The proof above does not rely on the enumeration.
