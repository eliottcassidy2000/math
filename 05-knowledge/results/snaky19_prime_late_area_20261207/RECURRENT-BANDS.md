# Large overdue bands recur for almost every individual conductor

**CONDITIONAL on Dirichlet GRH.** Fix $q=18480N$, put $c=\varphi(q)$, and sample prime conductors $X<d\le2X$ in the admissible progression $d\equiv q/2-1\bmod q$. For every fixed
$$
                       0<K<\frac{2}{\sqrt{3c}},
$$
the fraction of these conductors with the following property tends to one. After fixing $d$, the normalized uncentered overdue bill $D_d(Z)/Z^{3/2}$ exceeds $K\sqrt{\log d}$ on a set of **positive lower logarithmic density** in $Z$. In fact, in the variable $\log Z$ the set contains intervals of a fixed positive length with bounded gaps, for all sufficiently large starting times. The interval length and gap bound can depend on the individual conductor.

The same density-one family has recurrent signed excess in both directions, on potentially different bands. Here the signed bill is $\int_Z^{2Z}F_d(t)\,dt$, with $F_d(t)=t/c-\mu_d(t)$. Taking its positive excursions gives the displayed result for the actual positive bill. This is a statement about individual arithmetic clocks in a family of relative density one. For an arbitrary prescribed conductor the one-sign question remains open in this argument. No independence of zero ordinates or assumption on values at the central point enters. [Moving-conductor input](GROWING-CLOCKS.md) · [Fixed-clock explicit formula](SPECTRAL-AREA.md) · [Centered lag contrasts](CLOCK-RESOLUTION.md)

## Passing from an observed band to a recurrent band

The fixed-clock formula can be made uniform in the conductor in its elementary remainder. For almost every $t\ge2$,
$$
 F_d(t)=\sqrt t\,G_d(\log t)+O_q\!\left(\log(2d)+\log(2t)\right).
$$
Indeed for each nonprincipal primitive character $\chi$ of conductor $f$ under GRH one has $L'/L(1,\chi)=O(\log(2f))$. Subtract the logarithmic derivatives of the completed Hadamard product at 1 and 2. The difference of zero terms is absolutely bounded by $C\sum_\rho(1+|\Im\rho|^2)^{-1}\ll\log(2f)$ using the unit-interval zero count and the critical line. The conductor constants cancel, the gamma differences are bounded, and the Euler series at 2 is absolutely bounded. The functional equation gives the same $O(\log(2f))$ for the finite part of $L'/L$ at zero, after removing a possible trivial-zero pole. The remaining trivial-zero sum in the explicit formula is bounded for $t\ge2$ and a pole at zero can add $O(\log t)$. The zeta character is fixed. In inducing the remaining characters only primes dividing the fixed $q$ can be omitted, since the twist is primitive at $d$. Their contribution is $O_q(\log(2t))$. All relevant conductors are at most $qd$. [Classical explicit formula](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/16.0_pp_397_418_Explicit_formulae.pdf) · [Conductor-dependent zero counts](https://arxiv.org/abs/2005.02989)

In particular the normalized signed bill differs by $O_q((\log(2d)+\log(2Z))/\sqrt Z)$ from
$$
 T_d(\log Z)=\int_0^{\log2} e^{3v/2}G_d(\log Z+v)\,dv.
$$
For each fixed $d$ this is a continuous Bohr almost-periodic function, by the uniform local square approximation of the fixed-clock theorem. If a finite measured band puts $T_d$ strictly above a given level, continuity first supplies an interval with a margin. Almost periods supply translates of that interval with bounded gaps. The remainder tends to zero along these translates after $d$ is fixed. The argument also applies to $-T_d$. The uniformity in the elementary remainder is what allows the initial measured band to move with $d$.

## Two named prime clocks with a certified positive recurrent bill

**CONDITIONAL on GRH only for the primitive characters used by each clock; finite receipts EXACT.** At $q=18480$, each of $d=46199$ and $d=341879$ has $D_d(Z)/Z^{3/2}>10^{-4}$ on recurrent log intervals with bounded gaps. For the second conductor an earlier dyadic band had exactly zero bill. [The earlier finite bands](PHASE-DEBT.md)

Here is an explicit upper allowance for the difference between the arithmetic and spectral deficits, for this $q$ and $t\ge2$ away from jumps:
$$
       |F_d(t)-\sqrt t\,G_d(\log t)|
       \le 4\log q+2\log d+20+12\log(2t).
$$
For a nonprincipal primitive character of conductor $f$ write $\Lambda_\chi$ for its completed function. Subtract its Hadamard logarithmic derivatives at $2,-1$ and use the functional equation and GRH to get
$$
 S=\sum_\rho\frac{3/2}{9/4+(\Im\rho)^2}
     =\Re\frac{\Lambda_\chi'}{\Lambda_\chi}(2)
     \le \tfrac12\log f+\tfrac32.
$$
The last bound uses $|L'/L(2,\chi)|\le-\zeta'/\zeta(2)<1$ and $\psi(1),\psi(3/2)<1$ for the digamma function. In the difference at 1 and 2 the absolute sum of zero terms is at most $2S$, since $|2-\rho|/|1-\rho|\le3$. The difference of half-digamma terms is at most $\log 2$. Thus $|L'/L(1,\chi)|\le\log f+5$. The functional equation gives
$$
 \left|\operatorname{FP}_{s=0} L'/L(s,\chi)\right|\le2\log f+8 .
$$
Indeed the finite gamma contribution has absolute value $|\{\psi(1)+\psi(1/2)\}/2|<2$ for either parity, after removing the pole for an even character. The negative-integer trivial-zero tail is bounded by $\sum_{n\ge1}t^{-n}/n\le1$ and the zero residue can additionally cost $\log t$. The principal zeta explicit formula fits the same allowance with $f=1$. Inducing characters can cost at most $\log t$ for each prime divisor of $q$ in each of the two sums. There are five such primes, giving the claimed explicit allowance upon averaging the two primitive formulas.

Write $M=\exp(\mu_d(x))$ at the cuts below. It is an integer product of the receipt prime bases, each raised to its exact character weight. Its bit length alone suffices since $\log 2<0.7$.

| $d$ | $x$ | Nonzero receipts | Bit length of $M$ | Certified $F_d(x)>x/3840-0.7\,\operatorname{bits}(M)$ |
|---:|---:|---:|---:|---:|
| 46199 | 13,619,760 | 96 | 4270 | 557.8125 |
| 341879 | 17,519,040 | 127 | 5717 | 560.35 |

In each row $q\mid x$, so the whole interval $[x-q+2,x]$ has constant received mass. The debt anywhere in it is at most $(q-2)/3840<5$ below the displayed lower bound. The spectral allowance is below 300 in both rows. Thus $\sqrt t\,G_d(\log t)>250$ almost everywhere on the whole interval. In the band $[x/2,x]$ this gives a positive-part profile above $250(q-2)/(x/2)^{3/2}>10^{-4}$ in each case. The recurrence argument applies to the positive-part profile as well, using its continuity and the 1-Lipschitz property of the positive part. This certificate uses only integer arithmetic for the receipt counts and avoids evaluating any zeros or central values.

Run the following Python snippet to reproduce the full finite enumeration. The Legendre symbol is evaluated at the prime power $n$ itself.

```python
from math import isqrt

q = 18480
for d, x in ((46199, 13619760), (341879, 17519040)):
    assert all(d % k for k in range(2, isqrt(d) + 1))
    product, receipts = 1, 0
    for n in range(1 + q, x + 1, q):
        p = next((k for k in range(2, isqrt(n) + 1) if n % k == 0), n)
        cofactor = n
        while cofactor % p == 0:
            cofactor //= p
        if cofactor != 1:
            continue
        symbol = pow(n, (d - 1) // 2, d)
        weight = 0 if symbol == 1 else 1 if symbol == 0 else 2
        product *= p ** weight
        receipts += weight > 0
    print(d, receipts, product.bit_length())
```

## Detecting a large band using finitely many prime moments

Take $Z=X^\alpha$ and $Z_j=2^{-j}Z$, $0\le j<J$, with $\alpha,J$ fixed for now. Use the first-power signed normalized areas
$$
 S_j=\frac{1}{\sqrt{(4/3)Z_j\log Z_j/c}}\int_1^2
    \sum_{\substack{p\le Z_j u\\ p\equiv1\pmod q}}\log p\,(p/d)\,du.
$$
Each $S_j$ is a weighted linear form on the same prime-sign word. The fixed-progression prime number theorem gives maximal coefficient $O_q(\sqrt{\log Z_j/Z_j})$ and sum of absolute coefficients $O_q(\sqrt{Z_j/\log Z_j})$. The same comparison as in the moving-conductor theorem gives, uniformly in $d$ for each fixed bank,
$$
 \frac{1}{Z_j^{3/2}}\int_{Z_j}^{2Z_j} F_d(t)\,dt
        =\sqrt{\frac{4\log Z_j}{3c}}\,S_j+O_q(1).
$$
The deterministic base-progression error is $O_q(Z_j^{3/2})$ in integrated absolute value. Higher odd powers contribute $O_q(Z_j^{4/3}\log(2Z_j))$ after integration, and $d>2Z$.

For any fixed integer $r$ with $\alpha r<1$, all joint moments through degree $r$ agree up to $o(1)$ with those of a centered Gaussian vector $(Y_0,\ldots,Y_{J-1})$. To see this, each nonempty product of at most $r$ distinct prime signs has conductor-average $O_{q,r}(X^{-1/2}\log^3 X)$ by the GRH character estimate in the moving-conductor proof. Repeated signs cancel. The total moment error compared with independent signs is at most that bound times $O_{q,r,J}((Z/\log Z)^{r/2})=o(1)$. For independent signs the vanishing maximal coefficient and bounded squared coefficient norms give joint Gaussian moments by expansion into pairings. The covariance limits are those of the integrals of ordinary Brownian motion on the indicated dyadic bands, normalized to unit variance. Indeed first-power prefix covariance is $\sum_{p\le t,\,p\equiv1(q)}(\log p)^2\sim t\log t/c$. Integration uses $\int_1^2\int_1^2\min(u,v)\,du\,dv=4/3$. For distinct indices the earlier interval ends before the later one starts, giving
$$
              \operatorname{Cov}(Y_i,Y_j)=\frac98\,2^{-|i-j|/2}
                       \qquad(i\ne j).
$$

Let $H_m$ denote the normalized probabilists' Hermite polynomial of degree $m$, so these polynomials are orthonormal for $Y\sim N(0,1)$ and $zH_m=\sqrt{m+1}H_{m+1}+\sqrt m H_{m-1}$. Choose $m\ge1$, a polynomial $Q$ of degree at most $m$ with $\mathbb E Q(Y)^2=1$, and a level $\theta<\mathbb E[YQ(Y)^2]$. The polynomial
$$
                 P(z)=(z-\theta)Q(z)^2
$$
has positive Gaussian expectation and is nonpositive throughout $z\le\theta$. Take $r=4m+2$ and $\alpha<1/r$, so the mean and variance of $J^{-1}\sum_{j<J}P(S_j)$ converge as $X\to\infty$ to their Gaussian values. For jointly normal unit variables of correlation $\rho$, expanding $P$ in normalized Hermites bounds $|\operatorname{Cov}(P(Y_i),P(Y_j))|\le|\rho|\operatorname{Var}(P(Y))$. Summability of the displayed dyadic correlations bounds the limiting variance of the average by $O_P(1/J)$. Chebyshev's inequality gives
$$
 \limsup_{X\to\infty}\Pr_d\{\max_{j<J}S_j\le\theta\}\ll_P 1/J .
$$
The same bound holds with every $S_j$ negated. Here $J$ is chosen before taking $X\to\infty$. Since any finite bank may witness a recurrent peak, letting $J\to\infty$ proves density one for both signs. Even the cubic test $Q=(1+z)/\sqrt2$ works for every $\theta<1$.

For the stated constant take $\ell=\lfloor\sqrt m\rfloor$ and $Q=\ell^{-1/2}\sum_{h=m-\ell+1}^m H_h$. The recurrence gives
$$
 \mathbb E[YQ(Y)^2]=\frac2\ell\sum_{h=m-\ell+1}^{m-1}\sqrt{h+1}
                       =(2-o(1))\sqrt m .
$$
First choose $m$ large but fixed, then choose $\theta$ just below this expectation and $\alpha$ just below $1/(4m+2)$. The signed bill threshold from a successful band, divided by $\sqrt{\log d}$, approaches $\theta\sqrt{4\alpha/(3c)}$ since $\log Z_j/\log d\to\alpha$. These constants approach $2/\sqrt{3c}$ as $m\to\infty$. Choose parameters with a strict margin over the requested $K$. The transfer to $T_d$ costs $o(1)$ on each of these polynomial-size bands. This proves the theorem. The argument supplies a lower constant without an optimality assertion.

## What the Brownian path limit alone supplies

For any positive $A_X=o(\sqrt{\log X})$, choose $\log Z=o(\log X)$ with $\log Z\ge\sqrt{\log X}$ and $A_X=o(\sqrt{\log Z})$. The existing functional Brownian limit under GRH applies to every fixed collection of bands $Z, Z/2,\ldots,Z/2^{J-1}$ on this subpower scale. Its signed normalized integrals have exactly the Gaussian covariances above. The Gaussian bank has a positive entry with probability tending to one as $J\to\infty$, by the same variance argument with the cubic test at any $\theta\in(0,1)$. The elementary explicit-formula remainder on these initial bands is $o(1)$, so a fraction tending to one of conductors has recurring peaks above $A_X$. The finite-moment argument reaches the full $\sqrt{\log d}$ scale even where a functional central limit theorem on polynomial bands is unavailable.

The distinction from a sign assertion for every conductor already appears in the spectrum alone. A log-periodic negative function $-L e^{-y/2}/(1-e^{-L/2})$ on $0<y<L$, extended periodically, has Fourier coefficients $-1/(1/2+2\pi i n/L)$, including the central coefficient. It obeys the critical one-half mean-square regularity threshold and has a linear excess of negative signed multiplicities in every high frequency band. Its positive part is zero. The density-one result above uses actual prime signs at several observation scales to provide the missing sign witness.
