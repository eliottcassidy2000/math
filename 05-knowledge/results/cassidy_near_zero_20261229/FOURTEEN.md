# Fourteen adjacent counts suffice at order 160

**PROVED.** Even the smooth reference density in [the one-interval test](TENT.md) can be eliminated. Only positive gap counts on the same independent 160-tuples remain, with a fixed signed combination of fourteen counts. The total window has relative width less than $0.74\%$. The estimate for this combination is **OPEN**.

Use all the notation of that test and choose $p=160$. Define
$$
 P(z)=\prod_{j=0}^{12}(1-\lambda^{-(2j+1)}z)
           =\sum_{i=0}^{13}(-1)^i b_i z^i,\qquad b_i>0,
 \qquad J_i(R,M)=\int h(\lambda^{-i} R u)\,d\nu_M(u).
$$
Each measure $\nu_M$ uses the actual weights $r_2(m)$ with all 160 classes independent. Then $Y_{160}(X)\ll X^{1+\beta}$ at every scale is equivalent to the one-sided bound
$$
 \boxed{\displaystyle
 \sum_{\substack{M\in\mathcal M(R)\\ M\le N}}\sqrt M
       \left(\sum_{i\ \mathrm{odd}} b_i J_i(R,M)
                      -\sum_{i\ \mathrm{even}} b_i J_i(R,M)\right)
                    \le C_0 R^\beta }                               \tag{1}
$$
for $R=\lambda^k$, $k\ge0$, uniformly in $N$. The very same bands are used at all fourteen dilations in a comparison. Each summand is supported in
$$
                  c<R|\Delta|<c\lambda^{15}.
$$
The 14 tent centers are $c\lambda,\ldots,c\lambda^{14}$. Each tuple has nonzero weight in at most two tents. The specific scale ratio $\lambda=C$ comes from the calibrated rotation. The argument works for any fixed $1<\lambda<2$, with a changed width.

## Exact cancellation at the origin

Apply $P(T)$ to $D_N$ in the proof of the one-interval test, before discarding any bands. All inverse factors preserve upper bounds. Indeed on functions bounded in modulus by a multiple of $R^\beta$, the inverse of $1-\lambda^{-a}T$ is
$\sum_{i\ge0}\lambda^{-ai}T^i$
with weighted norm at most $(1-\lambda^{-a-\beta})^{-1}$. Hence (6) there still holds with an additional positive inverse and a finite constant.

The physical kernel is $K(t/R)/R$ for an even function $K$ with
$$
 \widehat K(x)=-\sum_{i=0}^{13}(-1)^i b_i h(\lambda^{-i}x),
 \qquad |K(s)|\ll\min(|s|^{26},(1+|s|)^{-2}).                    \tag{2}
$$
The large argument bound follows from the finite dilations of $\Psi$. At zero a term $s^{2j}$ in the physical kernel gains the multiplier $P(\lambda^{2j+1})$ since $T$ also changes the factor $1/R$. This vanishes through $j=12$. Equivalently all even moments through degree 24 of the signed frequency weight vanish. No lattice count or statistical assumption enters this cancellation.

The tail and endpoint estimates of (8) in the one-interval proof apply to $K$ unchanged, with adjusted constants. For a band retained at $R$ it remains to replace the cutoff $\mathbf1_{|t|\ge M}$ in $B_N$ by one. The range $1/8\le|t|<M$ still costs $O_\epsilon(R^\epsilon)$ in total by (5) there. For $|t|\le1/8$ the origin term in radial Poisson summation gives
$$
 S_M(t)=M^{1/4} I(t\sqrt M)+O_A(M^{-A}),\qquad
 I(v)=2\pi\int_0^\infty \phi(s^2)s^{-1/2}e(vs)\,ds.                  \tag{3}
$$
All nonzero lattice frequencies have gradient separated from zero on the rescaled support and $I$ is Schwartz. By (4) there and (2), the absolute cost of this range for one band is
$$
 \ll_\epsilon\frac{\sqrt M}{R^{27}}\int_{|t|\le1/8}
 |t|^{26}\left(M^{40}|I(t\sqrt M)|^{160}+M^{-1/2+\epsilon}\right)dt
 \ \ll_\epsilon\ \frac{M^{27}+M^\epsilon}{R^{27}}.
$$
This sums to $O(1)$ for $M\le R$. The remaining expression is exactly the left side of (1). The same absorption with the enlarged inverse constant proves both directions.

## Why fourteen appears here

For any nonzero combination of $s$ distinct positive dilations of the tent, annihilating the even moments indexed $0,\ldots,s-1$ is impossible. The coefficient matrix, after removal of nonzero row and column factors, is Vandermonde in the squared dilation ratios. The even moments of a single nonnegative tent are strictly positive.

The first surviving Taylor index $j$ of the physical kernel makes the uncut $|t|\le1/8$ contribution at $R=M$ proportional to $M^{39-3j}$ if $j\le12$. More precisely the leading coefficient is its Taylor coefficient times $\int v^{2j}|I(v)|^{160}dv\ne0$. This follows by (3) and [the physical comparison (4)](TENT.md#physical-normalization) with arbitrarily small fixed $\eta$, taking the large-scale limit before sending $\eta$ to zero. Thus even $j=12$ leaves order $M^3$. The same obstruction holds just inside the middle by taking $M$ dyadic comparable to $R^{1-10^{-4}}$. At $j=12$ the leading scale there is $M^{28}/R^{25}$.

This proves minimality for **two-sided suppression of the physical origin by fixed dilations of this tent**. It concerns this particular family of tests. For general $p$ the same calculation replaces $39-3j$ by $p/4-1-3j$, so the number of vanished coefficients can be increased at each fixed order.
