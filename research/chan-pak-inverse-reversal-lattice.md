# Counting backward from a height using two reversed residues

**PROVED.** Fix integers $h,t>0$, an address parity $e=0,1$ and an integer $c$. Write
$$
 F(n)=c+(h+t)n-hP(n),\qquad P(0)=0,\quad
 P(2a+j)=P(a)+j(a+(a\bmod 2))\quad(j=0,1).
$$
For every $X\ge2$ and $0\le W\le X$ the number of positive addresses of parity $e$ with $X<F(n)\le X+W$ is
$$
    W\,\lambda_e+O_{h,t,c}(X^{2/5}),\qquad
    \lambda_e=\frac1h\log\left(1+\frac h{2t+(1-e)h}\right).     \tag{1}
$$
The endpoints can be real. The statement includes the case of noncoprime $h,t$. It requires no hypothesis on primes. In particular **one prescribed integer** $T\ge2$ occurs at most $O_{h,t,c}(T^{2/5})$ times, using $X=T-1,\ W=1$ for $T\ge3$.

This is a bound on the number of answers to the [exact address inverse](chan-pak-address-incidences.md#an-exact-inverse-for-any-row), without a claim that the inverse runs that fast. It improves the square-root scale for the **unfiltered** local average in [the parity menu](chan-pak-parity-menu.md) and [the sevenfold profiles](chan-pak-seven-unrestricted-cube-root.md#how-many-of-the-ordinary-integers-can-this-reach). In particular, at every sufficiently large height the finite coprime menu still averages more than 13 presentations per odd integer in *every* interval of length $\gg X^{2/5+\epsilon}$ inside $[X,2X]$. A and C together still average only
$$
  2\left(\frac{\log(120/91)}{29}+\frac{\log(648/557)}{91}\right)
$$
presentations per odd integer there, when the lower count is read. The accompanying sevenfold tournament comes from the very same address. The previous estimates with growing moduli are separate. No assertion of a positive number of inverse addresses for each prescribed target follows from (1).

## The two-dimensional inverse

Let $Q$ be the least power of two at least $\sqrt X$. Write $R(n)=\sum_i n_i2^{-i-1}$ for the reversal fraction starting with the low bit. Take $n=Qa+s$ with $0\le s<Q$, and let $r$ reverse the bits of $s$ at width $\log_2 Q$. Then
$$
    n=Q(a+R(r)),\qquad Q R(n)=r+R(a).
$$
The parity restriction is exactly $eQ/2\le r<(e+1)Q/2$. Also $nR(n)-P(n)=O(\log(2+n))$, since in $nR(n)$ the terms with higher index in the first factor are the main terms of $P$, and the other terms and the adjacency corrections cost a bounded amount per bit. The bounds $0\le P(n)\le n$ give $n\asymp X$ at a hit for large $X$.

Write $A=h+t$ and choose the dyadic $B$ with $Q^{1/5}\le B<2Q^{1/5}$. Define $R_B(a)=R(a\bmod B)$ for every integer $a$. Use the periodic point set
$$
 \mathcal L_B=\{(a+R_B(r),r+R_B(a)):a,r\in\mathbb Z\}.
$$
The two coordinates change by at most $1/B$ from the exact fractions. The approximate inverse region in coordinates $x,y$ is
$$
  eQ/2\le y<(e+1)Q/2,\qquad
  g_X(y)<x\le g_{X+W}(y),\qquad
  g_D(y)=\frac{D}{AQ-hy}.                                       \tag{2}
$$
Here $x\asymp Q$, the slopes of both boundaries are bounded and their second derivatives are comparable to $1/Q$, including within distance one of the vertical range. The vertical test on $\mathcal L_B$ is exact since its endpoints are integers. In the horizontal test the uncertainty is $O(1/B+\log X/Q)=O(1/B)$. The converse comparison is valid too, since points within bounded distance of the two curved edges with $y$ in range have $a>0$ and $n\asymp X$. The area of (2) is exactly $\lambda_e W$.

## The Fourier saving from keeping both residues

Put $\delta=1/B$. Thicken (2) by moving its $y$ endpoints out by $2\delta$ and its bounding graphs out horizontally by $C\delta$ for a sufficiently large constant. Similarly form the inner region, shrinking all four boundaries. Convolve each indicator with a fixed nonnegative smooth probability bump rescaled to support in $[-\delta,\delta]^2$. The two smoothed counts on $\mathcal L_B$ bound the desired count, by the preceding error bounds and the uniform slope bound. Each area differs from $\lambda_e W$ by $O(Q/B)$. For $W\le C' Q/B$, with $C'$ fixed sufficiently large to ensure the inner graphs are ordered for all larger $W$, it suffices to use the upper bound at $C'Q/B$ and nonnegativity. All of this is for large $X$, with bounded cases absorbed in the constant.

Write $E(z)=\exp(2\pi i z)$ and $\widehat f(\xi)=\int f(z) E(-\xi\cdot z)\,dz$. Periodizing a smoothed indicator $f$ on the square of side $B$ and expanding in its absolutely convergent Fourier series gives
$$
 \sum_{p\in\mathcal L_B} f(p)=\frac1{B^2}\sum_{l,j\in\mathbb Z}
     \widehat f(l/B,j/B)\,S(l,j),\qquad
 S(l,j)=D(l,j)D(j,l),\quad
 D(l,j)=\sum_{u=0}^{B-1} E((lu+jR_B(u))/B).
$$
Indeed the offsets modulo $B$ carry the low bits of each coordinate into the small fractional part of the **other** coordinate. The zero term is the area. The trivial bound is $|S|\le B^2$. On a box of side $O(K)$ with $K\ge B$, we have
$$
                      \sum |S(l,j)|\ll K^2 B.                     \tag{3}
$$
For fixed $j$, summing $|D(l,j)|^2$ over a complete period of $l$ gives $B^2$ by character orthogonality. Use the analogous estimate in $j$ for $D(j,l)$ and apply Cauchy–Schwarz on the box. On the axis $l=0$ there is a stronger restriction. The factor $D(j,0)$ forces $B\mid j$. Then $D(0,j)$ forces $B^2\mid j$ since $R_B$ permutes the grid $0,1/B,\ldots,(B-1)/B$.

## Oscillation on the two curved boundaries

For either expanded or contracted unsmoothed domain let $I(l,j)$ denote the Fourier integral at $(l/B,j/B)$. The smoothing adds the multiplier
$$
 O\big((1+\max(|l|,|j|)/B^2)^{-4}\big)
$$
by integration by parts. For $l=0$ and $j\ne0$, integrating the interval length in $x$ against $E(-jy/B)$ gives $|I(0,j)|\ll QB/|j|$ by a single integration by parts. By the axis restriction and the smoothing this costs $O(Q/B)$ after the normalization $B^{-2}$.

For $l\ne0$, first integrate in $x$. This gives two terms of size at most $B/|l|$ times the absolute integral of the one-dimensional phase $(l g_D(y)+jy)/B$, ignoring constant phases. Two bounds suffice.

* For $|j|>C_1 |l|$ with $C_1$ larger than twice the slope bound, the derivative is monotone of magnitude $\gg |j|/B$. One integration by parts gives $|I(l,j)|\ll B^2/(|lj|)$. Indeed the reciprocal derivative has total variation at most twice its maximum magnitude. By the trivial bound for $S$ and the smoothing, the cost here is $O(B^2\log^2(2B))$.
* For $|j|\le C_1 |l|$, the second derivative has constant sign and magnitude $\gg |l|/(BQ)$. The absolute integral of the phase exponential is $O(\sqrt{BQ/|l|})$. The part where the derivative is smaller than $\sqrt{|l|/(BQ)}$ in magnitude has at most this length, and on either remaining interval use the preceding first derivative argument. Hence
$$
                  |I(l,j)|\ll \sqrt Q\, B^{3/2}|l|^{-3/2}.
$$

Group the second range dyadically by $K\le |l|<2K$. Before smoothing, the normalized cost is at most $O(\sqrt Q B^{3/2}K^{1/2})$ for $K<B$ by the trivial bound, and $O(\sqrt Q B^{1/2}K^{1/2})$ for $K\ge B$ by (3). The first bound at $K$ close to $B$ would be too large. Use instead the following small-box strengthening of (3),
$$
                     \sum |S|\ll K B^2 \quad (K<B).
$$
In fact the same Cauchy–Schwarz proof uses one complete period for each of $O(K)$ fixed indices. Thus the actual normalized bound for $K<B$ is $O(\sqrt Q B^{3/2}K^{-1/2})$. Both ranges sum, with the smoothing, to $O(\sqrt Q B^{3/2})$. This balances $Q/B$ at the chosen $B$, giving $O(Q^{4/5})=O(X^{2/5})$ and proving (1).

## Sharpening the exponent by pairing binary digits

**PROVED.** In (1) one can in fact replace $2/5$ by
$$
       \theta=\frac{1+\alpha}{3+2\alpha}<0.39522,\qquad
       \alpha=\log_2\sqrt{2+\sqrt2}.
$$
This also sharpens the maximum preimage exponent. We give the modification because it is a direct gain from using the binary geometry of the translations in addition to their orthogonality.

For $B=2^d$ and any real $b$,
$$
       \frac1B\sum_{l=0}^{B-1}\sup_{0\le v\le1}|D(l,B(b+v))|
                       \ll B^{\alpha/2}.                         \tag{4}
$$
Indeed, expand in the bits of the summation variable in $D$ to get the product
$$
          \prod_{i=0}^{d-1}\big(1+E(l/2^{d-i}+(b+v)/2^{i+1})\big).
$$
For $v$ fixed, process factors in order of increasing $d-i$. In a consecutive pair, conditional on the lower bits of $l$ already exposed, the four values of the two new bits index four equally likely options $j=0,1,2,3$. After taking absolute values the pair has the form
$$
        4|\cos\pi(s+j/2)\cos\pi(t+j/4)|
$$
for some $s,t$. Its mean is bounded by
$$
 |\cos\pi s|L(t)+|\sin\pi s|L(t+1/4)
       \le\sqrt{2+\sqrt2},\qquad L(t)=|\cos\pi t|+|\sin\pi t|,
$$
since $L(t)^2=1+|\sin 2\pi t|$. Each pair depends only on the bits exposed so far. Iterated conditioning therefore gives the bound in (4) for fixed $v$, at cost at most two for an unpaired factor. The identical estimate up to an absolute factor holds with any one factor omitted, by bounding its pair by two. To take the supremum in (4), bound by the absolute initial value plus the integral of the absolute derivative of the complex product. Each differentiated factor costs $2\pi/2^{i+1}$, so the estimates with one omission sum geometrically.

On each square of dual frequencies $l,j$ of side $B$ aligned at multiples of $B$, bound $|D(l,j)|$ by (4)'s supremum for that $j$-block, which depends only on $l\bmod B$, and bound $|D(j,l)|$ symmetrically. The two sums factor. Covering a larger box gives $\sum|S|\ll K^2 B^\alpha$ for $K\ge B$ in place of (3). The contribution of those dyadic scales after smoothing is now $O(\sqrt Q B^{1/2+\alpha})$.

For $K<B$, $K\le |l|<2K$ gives $0<|l|<B$, so $D(l,0)=0$ and $|D(l,j)|\le 2\pi |j|$ by subtraction. The other factor is at most $B$. On $|j|\le C_1|l|$, the box sum is therefore $\ll K^3 B$ in addition to $\ll K B^2$. Switching at $K=\sqrt B$ gives total $O(\sqrt Q B^{5/4})$ on these scales. This is smaller than the new large-scale bound. The nonstationary terms still cost $O(B^2\log^2(2B))$. Choosing a dyadic $B\asymp Q^{1/(3+2\alpha)}$ balances the dominant errors $Q/B$ and $\sqrt Q B^{1/2+\alpha}$. Since $Q\asymp\sqrt X$, this proves the claimed exponent.

## One prime invisible to the reversal

One can impose $a-r\equiv d\bmod m$ for any fixed odd $m$ in this proof. The main term is divided by $m$, with both error exponents unchanged up to factors depending on $m$. Split into the $m$ allowed pairs of residues $(a_0,r_0)$. For each pair the translation square has side $mB$. The first dual factor becomes
$$
  \sum_{u=0}^{B-1}E\left(\frac{l(a_0+mu)+jR_B(a_0+mu)}{mB}\right),
$$
and the other swaps the two frequencies and uses $r_0$ in place of $a_0$. On the axis $l=0$, summing the products over all $m$ pairs is essential. The first factor is then independent of $a_0$ because its reversals permute the grid. The second factor summed over $r_0$ forces $mB\mid j$. The first now forces $mB^2\mid j$, as needed for the axis estimate. A single prescribed pair would lose this cancellation.

Off that axis, take absolute values separately for each residue pair. Orthogonality in $l\bmod B$ is unchanged after discarding the common phase. In (4) change variables to $v=(a_0+mu)\bmod B$ in the dual sum. Its linear phase in $v$ now has frequency $m^{-1}l\bmod B$, a permutation over each block. The fractional phase parameter $j/(mB)$ varies by at most one on such a block, so the digit estimate applies. All geometric bounds absorb fixed factors of $m$.

In particular if $3\mid h$ and $3\nmid t$, one can prescribe $F(n)$ modulo 3, with (1)'s main term divided by three. For $Q=2^w$ the binary reversal gives $s\equiv (-1)^{w-1} r\bmod3$, hence $n\equiv(-1)^w(a-r)\bmod3$. Since $F(n)\equiv c+tn\bmod3$, each desired output class prescribes exactly one difference. For the [relabelled 23 row](chan-pak-remarking-23-and-seven.md) this filters the pair $F,F+2$ jointly away from divisibility by three by choosing $F\equiv2\bmod3$. It does not imply that either value is prime.

## Scope

The source object is a binary address. Keeping both reversed residues gives a translated lattice point, which still determines the address by taking integer parts. Losing the high bits in the translations costs the boundary thickness $1/B$. The gain in (3) concerns the **joint** transform of these translations. Bounding each residue cell separately would lose that factor. Even when the average multiplicity exceeds one, concentration on a proper subset is compatible with (1). The [three-tenths placement theorem](chan-pak-two-root-window.md) gives a finer bound on gaps. The new bound controls the abundance and maximum multiplicity, not the size of the largest gap.

**FINITE-EXACT companion.** Run `python3 -B 04-computation/experiments/chan_pak_inverse_reversal_lattice.py`. The [checker](../04-computation/experiments/chan_pak_inverse_reversal_lattice.py) compares the exact and rounded coordinates with the forward count, implements the target-driven lattice search, and shows local counts and maximum inverse sizes on finite bands. It uses integer bounds in the search. The estimates above do not depend on the experiment.
