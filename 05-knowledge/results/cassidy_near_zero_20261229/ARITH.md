# A rational form of the surviving signed excess

**PROVED reduction for the actual disk, using Bloom and Maynard's additive energy bound.** One can change the square-root phase problem to a rational phase problem in the squared radius. The Gaussian divisor identity forces two different phase factors according to the denominator modulo four. The denominators of the **sums** of frequencies can then be used to remove part of the near-zero spectrum.

At order $p=160$, write the signed total rational frequency in lowest terms as $\lambda=u/v$. It suffices to bound a signed sum restricted simultaneously to

* $0<|\lambda|\le R^{-2+\eta}$ for any fixed $\eta>0$,
* $v>R^{4/3}M^{79/3}$,
* no exact additive relation with coefficients $0,1,-1$ among the 160 positive frequencies.

The sum uses the actual Fourier weights below. The contribution of **all** final frequencies with $v\le R^{4/3}M^{79/3}$, including zero, is $O_\epsilon(R^{1+\epsilon})$ even after taking absolute values of the individual integrated terms. The rest is **OPEN**. This threshold concerns the reduced sum of rational frequencies after transformation. It is not a new spacing estimate for individual sums of radicals.

## From two squares to odd and fourfold denominators

Use $R,M,\phi,w,S_M,Y_p$ from [the band proof](../cassidy_same_shells_20261229/BANDS.md). Put $H=R/\sqrt M$, $\tau=t/R$, $e(x)=\exp(2\pi ix)$, $\chi=\chi_{-4}$, and take a real smooth $W$ on the positive axis, one through $1/2$, zero from 2 on, with $W(z)+W(1/z)=1$. Set
$$
 B(z)=\sum_{j\ge1}\frac{\chi(j)}{j}W(jz).
$$
This vanishes for $z\ge2$. It and all fixed iterates of $z\,d/dz$ on it are bounded, by partial summation for $B$ and direct summation on $j\asymp 1/z$ for its derivatives. For coprime positive integers $a,q$ define
$$
 (c_q,\gamma(a,q))=
 \begin{cases}
 (1,\chi(q)),& q\text{ odd},\\
 (4,-2i\chi(a)),&4\mid q.
 \end{cases}
$$
Omit $q\equiv2\bmod4$. With $\tau\in[1/2,3]$ use
$$
 C_{a,q}(\tau)=
 \frac{4e(1/8)\gamma(a,q)}{a\sqrt t}\,
 B\left(\frac q{c_q t}\right)
 \phi\left(\left(\frac{2at}{q\sqrt M}\right)^2\right),\qquad
 T_M(t)=\sum_{a,q}C_{a,q}(\tau)e(at^2/q).
$$
The sum is over reduced fractions, with $H\ll q\ll R$ and $a\asymp q/H$ on the support. In particular
$$
 \boxed{\displaystyle S_M(t)=T_M(t)+O_\epsilon(R^{-1/2+\epsilon}M^{-1/2}).}  \tag{1}
$$
The factor $-2i$ comes from the finite Fourier transform of the mod-four character.

To prove (1), first use [physical Poisson summation](../cassidy_same_shells_20261229/SQUARES.md#two-descriptions-one-expansion) with $f_t(y)=\phi(|y|^2/M)|y|^{-3/2}e(t|y|)$. Then
$$
 S_M(t)=\sum_{n\ge1}r_2(n)\widehat f_t(\sqrt n,0)+O_A(R^{-A}),
$$
with negative Fourier sign, omitting the rapidly decreasing origin term. Linearizing the radial transform at $n=t^2$ gives the more convenient form
$$
 S_M(t)=\frac{e(1/8)}{\sqrt t}
   \sum_{n\ge1}r_2(n)\,K_\tau((n-t^2)/H)
   +O_\epsilon(R^{-1/2+\epsilon}M^{-1/2}),\qquad
 K_\tau(s)=\int_0^\infty \frac{\phi(u^2)}u e(-su/(2\tau))\,du .            \tag{2}
$$
Indeed use the [fixed-order $J_0$ expansion](https://dlmf.nist.gov/10.17#i) as in the Poisson argument. On $R/4\le\sqrt n\le4R$ the leading term with phase $t-\sqrt n$ is
$$
 e(1/8)n^{-1/4}\int_0^\infty \frac{\phi(u^2)}u
                       e((t-\sqrt n)\sqrt M u)\,du.
$$
The other sign costs an arbitrary negative power. Write $s=(n-t^2)/H$. Since $(t-\sqrt n)\sqrt M=-sR/(t+\sqrt n)$, the change in phase coefficient is $O(s^2/(R\sqrt M))$ and the amplitude has relative error $O(|s|/(R\sqrt M))$. The interpolated arguments have modulus comparable to $|s|$, so Schwartz decay gives total per-label error
$O_B(R^{-1/2}(R\sqrt M)^{-1}(1+|s|)^{-B})$
including the lower Bessel terms, by taking the expansion sufficiently far. Outside that interval both tails are negligible by the same Poisson argument and rapid decay. Summing with $r_2(n)\ll_\epsilon n^\epsilon$ over $O(H)$ indices per unit of $s$ proves (2).

Insert $r_2(n)=4\sum_{bd=n}\chi(b)$. In every summand split one as
$W(b/\sqrt n)+W(d/\sqrt n)$ and freeze $\sqrt n$ at $t$. The error is again covered by (2), since the relative change on the central range is $O(|s|/(R\sqrt M))$ and there are $n^{o(1)}$ divisors. For each fixed $b$ in the first part sum over $d\in\mathbb Z$. For each fixed $d$ in the second sum over $b\in\mathbb Z$ with the character. The extensions at nonpositive indices cost an arbitrary negative power by the decay of $K_\tau$ and the frozen cutoffs.

Under the positive Fourier sign $K_\tau$ transforms at $v>0$ to $v^{-1}\phi((2\tau v)^2)$ and vanishes at $v\le0$. Thus in the first part the nonzero Poisson frequencies are $\ell/b$, $\ell>0$, with multiplier $H/b$ times that transform at $H\ell/b$, and character $\chi(b)$. In the second part they are $\ell/(4d)$ with multiplier $H/(4d)$ times the transform at $H\ell/(4d)$ and character sum
$$
             \sum_{r\bmod4}\chi(r)e(-r\ell/4)=-2i\chi(\ell).
$$
The shift supplies $e(t^2\ell/b)$ or $e(t^2\ell/(4d))$. Reducing the fractions, the first type has $b=jq,\ell=ja$ with $q$ odd. The second has $4d=jq,\ell=ja$ with $4\mid q$. Only odd $j$ contribute to either. In both cases the scalar after removing the reduced character and the common factors is $\chi(j)/(ja)$. Summing over $j$ gives $B$, proving (1).

## Rational additive energy with a prescribed final denominator

All fixed $\tau$-derivatives of $C_{a,q}$ are bounded by a constant times
$$
                  h_{a,q}=\frac{H}{q\sqrt R}
$$
on the union of possible supports. Use zero outside $H\ll q\ll R$ and $a\asymp q/H$, with fixed sufficiently large comparison constants. We prove for any even $p\ge4$, any choice of signs and any reduced rational $u/v$ with $v>0$,
$$
 \boxed{\displaystyle
 \sum_{\sum_i\pm a_i/q_i=u/v}\prod_{i=1}^p h_{a_i,q_i}
       \ll_{p,\epsilon} R^\epsilon M^{-p/4}v^{-1/2}.}                    \tag{3}
$$
The same estimate without $v^{-1/2}$ holds with any number $j\ge1$ of slots and $M^{-j/4}$.

For a finite rational frequency sum write $\|\cdot\|_{r,*}$ for its $L^r$ norm averaged over a common period of its frequencies. Expanding an even power with unit coefficients counts equal sums, and this norm is invariant under any common affine rescaling of the frequencies with nonzero rational slope. By [Bloom–Maynard, Theorem 2](https://arxiv.org/pdf/2011.13266#page=2), the $p$-norm of a sum over reduced fractions in $[0,1]$ with denominators at most $Q'$ and at most $N$ fractions per denominator, with coefficients of magnitude at most one, is bounded by $(Q'N)^{1/2}$ times a fixed logarithmic power. Indeed bound the expansion absolutely and use their energy estimate. This also holds for $p=2$ by direct counting. Thus a bounded interval of any fixed length gives the same bound by splitting into unit translates.

Restrict one slot to $q\asymp Q$. With $Q'\asymp Q$, $N\asymp Q/H$, the norm with coefficients $h_{a,q}$ is at most
$$
        R^\epsilon\frac H{Q\sqrt R}\sqrt{Q\cdot Q/H}
              =R^\epsilon M^{-1/4}.
$$
Sum over dyadic $Q$. Extracting any frequency from a product of $j$ sums by period averaging and using Hölder with a sufficiently large even exponent gives the assertion without the $v$ saving.

To save in $v$, prescribe
$$
 b_i=(q_i,v),\quad m_i=\gcd(b_i,\operatorname{lcm}_{j\ne i} b_j),
 \qquad c_i=b_i/m_i .
$$
Here $c_i$ is local to this proof and unrelated to $c_q$ in (1). There are at most $\tau(v)^p\ll_{p,\epsilon}R^\epsilon$ choices for the list of $b_i$, since $v\mid\operatorname{lcm}_i q_i\ll_p R^p$. We also have $\operatorname{lcm}_i b_i=v$. Write $q_i=b_i r_i$.

If a prime $\ell$ divides $c_i$, the largest exponent $d$ of $\ell$ among the $b_j$ occurs at $i$ alone and is $v_\ell(v)$. Then $q_i$ also has valuation exactly $d$. A larger exponent could not cancel in the signed sum, because each other $q_j$ has valuation less than $d$. Multiplying the equality by $\ell^d$ and reducing modulo $\ell^{v_\ell(c_i)}$ forces
$$
 a_i\equiv \pm u\,\frac{b_i/\ell^d}{v/\ell^d}\,r_i
                                    \pmod{\ell^{v_\ell(c_i)}} .
$$
Consequently there is a fixed $h_i$ modulo $c_i$ with $a_i\equiv h_i r_i\bmod c_i$ for all terms in this slot. This crucial condition uses the **reduced final denominator**, even if the original denominators have common factors.

Fix the slot and suppress $i$. Transform the frequencies by
$$
       \frac aq\longmapsto\frac{b}{c}\frac aq-\frac{h}{c}
                     =\frac{(a-hr)/c}{r}.
$$
The new fractions are reduced because $a$ and $r$ are coprime. They have denominator $\ll Q/b$ and lie in an interval of length $O(m/H)$. If $m\le H$, at most $O(Q/H)$ fractions occur per denominator. The preceding norm estimate saves $b^{-1/2}$. If $m>H$, split into $O(m/H)$ unit intervals, using at most $O(Q/b)$ fractions per denominator in each one. The resulting norm bound, including the weights, is
$$
 R^\epsilon\frac H{Q\sqrt R}\frac mH\frac Qb
     = R^\epsilon M^{-1/4}\frac1{c\sqrt H}.
$$
In both cases the bound is $O_\epsilon(R^\epsilon M^{-1/4}m^{1/4}/\sqrt b)$, since $m\le b\ll R\le H^2$. Finally
$$
                 \prod_i m_i\le(\prod_i b_i/v)^2 .
$$
Prime by prime the sum of the exponents in the $m_i$ is the sum of all exponents in the $b_i$ except that a unique largest exponent is lowered to the second largest. This is at most twice the sum excluding one largest exponent. Thus the product of the norm factors saves at least $v^{-1/2}$. Apply Hölder on the original frequencies, which meet the separate restrictions just proved, and sum over dyadic scales and the lists of $b_i$. This proves (3).

## Deletion and the final signed sum

By (1), $\sum_M\sqrt M\int w(t/R)|T_M(t)|^p\,dt$ and $Y_p(R)$ bound one another up to constant factors and $O_{p,\epsilon}(R^{1+\epsilon})$. Indeed the $p$th power of the uniform error integrates within that allowance. Expand with the first $p/2$ frequencies positive and the other half negative.

Discard any tuple whose positive fractions admit a nontrivial relation with coefficients $0,\pm1$, allowing signs independent of the expansion. For each nonempty intersection in inclusion-exclusion, consider the selected relations in any fixed order. Given earlier slots, the new slots of the next relation must sum with signs to a prescribed rational. The bound without $v$ in (3) costs $R^\epsilon M^{-j/4}$ for $j$ new slots. If no slots are new, bound the indicator by one. Apply these estimates from the last group back to the first. Uninvolved slots still sum to factors of $T_M$ or its conjugate. Thus at each $t$ the cost is
$$
 O_{p,\epsilon}\left(R^\epsilon
                   \sum_{j=1}^p M^{-j/4}|T_M(t)|^{p-j}\right).
$$
After integration and summation, this can be absorbed with any fixed small coefficient on the full moment at cost $O_{p,\epsilon}(R^{1+\epsilon})$, by Young's inequality and $p\ge4$.

Each remaining tuple contributes
$$
 R\sqrt M\int w(\tau)
 \prod_{i\le p/2} C_{a_i,q_i}(\tau)
 \prod_{i>p/2}\overline{C_{a_i,q_i}(\tau)}
                 e(R^2\tau^2\lambda)\,d\tau ,
 \qquad
        \lambda=\sum_{i\le p/2}\frac{a_i}{q_i}
                       -\sum_{i>p/2}\frac{a_i}{q_i}.
$$
This is bounded by $O_{p,B}(R\sqrt M(1+R^2|\lambda|)^{-B}\prod_i h_{a_i,q_i})$ for every $B$ by integration by parts. Frequencies with $|\lambda|>R^{-2+\eta}$ have arbitrarily small total cost since the original absolute mass is polynomial.

Even before deleting exact relations, the value $\lambda=0$ costs at most $O_\epsilon(R^{1+\epsilon}M^{1/2-p/4})$ by (3). For nonzero $\lambda=u/v$ with $v\le V$, summing the absolute bounds using (3) costs at most
$$
 \begin{aligned}
 &O_{p,\epsilon}\left(
 R^{1+\epsilon}M^{1/2-p/4}
       \sum_{v\le V}v^{-1/2}\sum_{u\ge1}(1+R^2u/v)^{-2}
                                  \right)\\
 &\qquad\qquad=O_{p,\epsilon}\left(R^{1+\epsilon}M^{1/2-p/4}
                                     V^{3/2}/R^2\right).
 \end{aligned}
$$
Here the inner sum is at most $v/R^2$ by integral comparison. Take $V=R^{4/3}M^{(p-2)/6}$ and sum over dyadic bands, decreasing $\epsilon$ beforehand. These absolute bounds also apply to the surviving subset after deletion.

Write $Z_p^{\rm rat}(R)$ for the real part of the sum of the displayed integrals over dyadic $M\le R$ and the remaining tuples. We have proved
$$
          Y_p(R)\ll_p R^{1+2\delta}\quad\Longleftrightarrow\quad
          Z_p^{\rm rat}(R)\ll_p R^{1+2\delta}.
$$
The criterion also applies to a specified collection of bands. By the [square-product deletion](../cassidy_same_shells_20261229/SQUARES.md), at 160 this is precisely the budget sought from the independent square classes. The transformation is performed on the full sum, so it gives equivalent moment questions rather than a map between individual tuples. The cost of small reduced denominators is now bounded without a cancellation hypothesis. The remaining large denominators need a signed estimate using the two character factors and the oscillation of the integral.

## Unconditional cancellation of small numerators

One can impose a further condition on **each** positive individual frequency. Before forming any tuples, discard every term with
$$
                           a\le A=M^{9/20}R^{-2/5}.                    \tag{4}
$$
This is a growing range whenever $M\ge R^{8/9+\eta}$ for fixed $\eta>0$. The conclusion still applies to the remaining tuples and the same $\lambda$ restrictions. This cancellation uses the mod-four structure in (1). Arbitrary coefficient phases in place of $\gamma(a,q)$ would destroy the argument.

Assume $A\ge1$. Put $F=R\sqrt M$. At fixed $a$ the relevant $q$ have size $Q=aH$. Remove $(q,a)=1$ by inclusion-exclusion over divisors $d\mid a$. Resolve $\gamma(a,q)$ by the four possible residue classes of $q$ modulo four. Each resulting progression has step comparable to $d$ with at most four choices. The weight after removing the constant factors has bounded variation uniformly, by the derivative bounds on $B,\phi$ and $q\asymp Q$. The phase $at^2/q$ on the progression has derivatives in its index of orders $j=1,\ldots,4$ of constant sign and magnitude comparable to $F/N^j$, where $N=Q/d$.

Here $H\le N\le AH=R^{3/5}M^{-1/20}$, so
$N^{9/4}\le F\le N^3$ since $R^{8/9}\le M\le R$. Every partial sum over such a progression costs
$$
                           O(F^{1/14}N^{5/7}).                        \tag{5}
$$
For clarity, the elementary differencing steps are as follows. If a second derivative has constant sign and size comparable to $G/N^2$, the normalized bound after division by $N$ is
$O(\sqrt G/N+1/\sqrt G)$. To see it, for $G\ll N^2$ remove regions where the first derivative lies within $c\sqrt G/N$ of an integer. There are $O(1+G/N)$ regions by monotonicity, each with $O(1+N/\sqrt G)$ integer arguments. The complementary sums each cost $O(N/\sqrt G)$ by telescoping consecutive exponentials divided by their one-step ratio minus one and summing by parts. The increment is monotone and lies in the same gap between integers on steps wholly inside the region. For $G\gg N^2$ use the trivial bound.

For a third derivative of size $G/N^3$ with $1\le G\le N^3$, use shifts $1\le h\le J\asymp NG^{-1/3}$. The squared normalized bound is at most a constant times $J^{-1}$ plus the mean of normalized absolute difference sums, by averaging translates with zero extension and using Cauchy–Schwarz. The second derivative estimate with size parameter $Gh/N$ then gives a normalized third derivative bound
$O(G^{1/6}N^{-1/2}+G^{-1/6})$.
Apply the same differencing to the fourth derivative, now with $J\asymp(N^4/F)^{1/7}$. The third derivative parameters are $G=Fh/N$ in the stated range. After taking square roots the normalized bound is
$$
 O\left(F^{1/14}N^{-2/7}+F^{-1/14}N^{1/28}\right).
$$
The first term dominates for $F\ge N^{9/4}$, giving (5).

Restoring coefficients, summing over $d\mid a$ and $a\le A$, the discarded polynomial is bounded pointwise by
$$
 \ll_\epsilon R^\epsilon R^{-1/2}F^{1/14}H^{5/7}A^{5/7}
       = R^\epsilon R^{2/7}M^{-9/28}A^{5/7}=R^\epsilon.
$$
Its normalized second moment under $w(t/R)\,dt/R$ is $O_\epsilon(M^{-1/2}R^\epsilon)$. Indeed any sublist of the distinct reduced fractions has spacing $\gg R^{-2}$, so the integrated Gram matrix after removing the $h_{a,q}$ envelopes has bounded absolute row sums by two integrations by parts. The sum of the squared envelopes is $O(M^{-1/2}\log(2R))$ by dyadic counting. Use the pointwise estimate for $p-2$ factors. Thus the total discarded $p$th moment is $O_{p,\epsilon}(R^{1+\epsilon})$ with the band normalization. The triangle inequality transfers the budget in both directions, and all preceding additive-energy deletions apply to the restricted list.
