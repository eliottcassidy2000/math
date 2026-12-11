# Every finite collection of shifted prime clocks has linearly independent high-frequency signals

**CONDITIONAL on Dirichlet GRH for the fixed clock's primitive characters and twists.** For one admissible fixed pair $(q,d)$ let $G(y)$ be the limiting signed normalized prime deficit at logarithmic time $y$. Its exact mean-square Sobolev threshold is $1/2$. Measuring signed area over one multiplicative window raises the threshold to $3/2$. Both thresholds persist for every nonzero finite linear filter of distinct fixed conductors at distinct shifts. In particular, the difference of adjacent dyadic windows retains them. The two directional positive costs at every nonzero lag each have positive mean, and at least one has exact area threshold $3/2$.

Here mean square is logarithmic translation mean, or Haar mean on the compact closure of the joint frequency orbit. Write $H^s$ for the space of mean-square almost-periodic functions with $\sum_\gamma(1+|\gamma|^2)^s|\widehat f(\gamma)|^2<\infty$. This is regularity along the time direction of that compact group. The local square estimates, signed coefficients, and nonvanishing multiplier of one dyadic window come from the [fixed-clock explicit formula](SPECTRAL-AREA.md). The following lower bound uses the conductor of the twist.

## More twist zeros than untwisted zeros

Let $\chi$ run over characters modulo $q$, and let $f_\chi$ be its primitive conductor. The primitive conductor of the twist by $(\cdot/d)$ is $df_\chi$, since $d\nmid q$ and the primitive components have coprime conductors. Let $m_\gamma$ be the total multiplicity of untwisted zeros at height $\gamma$ minus the twisted multiplicity there. Then
$$
 c_\gamma=\frac{m_\gamma}{\varphi(q)(1/2+i\gamma)}.
$$
Conjugate pairing over the entire character family gives a real signal. The central term affects no high-frequency assertion. The two-sided Riemann–von Mangoldt count for a primitive character of conductor $f$ is $T\pi^{-1}\log(fT/(2\pi e))+O_f(\log(2T))$, with the ordinary zeta count at conductor one. Subtract at $T$ and $2T$ and sum over the fixed family to obtain
$$
 \sum_{T<|\gamma|\le2T}m_\gamma
  = -\frac{\varphi(q)\log d}{\pi}T+O_{q,d}(\log(2T)).
$$
This counting identity is unconditional. GRH is used to identify the numbers on its left with the coefficients of the fixed normalized deficit. [Bennett–Martin–O'Bryant–Rechnitzer, *Counting zeros of Dirichlet L-functions*](https://arxiv.org/abs/2005.02989) · [Classical count and explicit formula](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/16.0_pp_397_418_Explicit_formulae.pdf)

Since the $m_\gamma$ are integers, $\sum m_\gamma^2\ge|\sum m_\gamma|$. Thus, for sufficiently large $T$ depending on the pair,
$$
 \frac{\log d}{\varphi(q)T}\ll
 \sum_{T<|\gamma|\le2T}|c_\gamma|^2
 \ll_{q,d}\frac{\log^2(2T)}{T}. \tag{1}
$$
For the upper bound sum the squares of the unit-block bounds $b_j=\sum_{j\le\gamma<j+1}|c_\gamma|\ll_{q,d}\log(2+|j|)/(1+|j|)$. Dyadic summation of (1) gives $G\in H^s$ precisely for $s<1/2$. In particular the mean-square signal cannot reduce to a constant, even with unrestricted coincidences among zeros.

## Prime tests separate every conductor and every fixed lag

**PROVED under the same input.** Fix the common $q$, distinct admissible prime conductors $d_1,\ldots,d_k$ and distinct real shifts $h_1,\ldots,h_m$. At an ordinate in the union of their spectra, write $b_{i,\gamma}=m_{i,\gamma}/\varphi(q)$, taking zero in absent components. For any array of real coefficients $u_{ij}$ consider
$$
 H(y)=\sum_{i,j}u_{ij}G_i(y+h_j),\qquad
 B_\gamma=\sum_{i,j}u_{ij}\,b_{i,\gamma}e^{i\gamma h_j}.
$$
The Fourier coefficient of $H$ is $B_\gamma/(1/2+i\gamma)$. For every sufficiently large $T$ one has
$$
 \sum_{T<|\gamma|\le2T}|\widehat H(\gamma)|^2
      \gg_{q,\mathbf d,\mathbf h}\frac{\sum_{i,j}|u_{ij}|^2}{T\log T}.
 \tag{2}
$$
Thus the matrix of inner products of all shifted channels in **each** high frequency band has a positive least eigenvalue with the stated lower bound. Dyadic summation gives divergence of the critical $H^{1/2}$ energy even for coefficient arrays that cancel the unweighted conductor count: the lower bound at successive bands is a constant times $1/n$ for $T=2^n$. The unit-block upper bounds give membership at every exponent below $1/2$.

To isolate component $(i,j)$, choose a prime $p_i\equiv1\pmod q$ with $(p_i/d_i)=-1$ and $(p_i/d_l)=1$ for $l\ne i$. CRT and Dirichlet's theorem on primes in progressions give infinitely many choices. Make $p_i$ sufficiently large that all $p_i e^{h_v-h_j}$ exceed 1 and, for every $v\ne j$, none is a prime power. This excludes only finitely many primes: irrational ratios give nonintegers, a noninteger rational ratio stays nonintegral away from its denominator primes, and an integer ratio greater than one has a prime factor different from $p_i$ once $p_i$ avoids its prime factors. The same prime for a given $i$ can meet all these conditions for the finite set of shifts.

For a primitive character $\psi$ and any fixed $x>1$, the two-sided Landau–Gonek formula gives, on GRH,
$$
 \sum_{T<|\gamma_\psi|\le2T}x^{i\gamma_\psi}
   =-\frac{T}{\pi\sqrt{x}}\psi(x)\Lambda(x)+O_{x,\psi}(\log(2T)).
$$
The main term is zero for a noninteger or an integer with at least two distinct prime divisors. The formula at conductor one follows from Landau's formula for zeta. [Bhowmik–Halupczok–Matsumoto–Suzuki, Proposition 2](https://pro.univ-lille.fr/fileadmin/user_upload/pages_pros/gautami_bhowmik/Publications/gap.pdf#page=14) · [Gonek on Landau's formula for zeta](https://www.sas.rochester.edu/mth/people/faculty/gonek-steve/assets/pdf/8-landau-form.pdf)

Apply this formula to each coordinate of the sum
$$
 \sum_{T<|\gamma|\le2T} B_\gamma (p_i e^{-h_j})^{i\gamma}
  =-\frac{2T\log p_i}{\pi\sqrt{p_i}}u_{ij}
    +O_{q,\mathbf d,\mathbf h,\mathbf p}(\|u\|_2\log(2T)).
$$
Only shift $h_j$ places the probe at the prime $p_i$. At that prime every untwisted character equals one. Subtracting its twist gives $1-(p_i/d_l)$, which equals two exactly in the selected conductor. This proves the displayed identity including its normalizer. Pick an entry with maximal $|u_{ij}|$. Its main term is $\gg T\|u\|_2$ for every sufficiently large $T$, uniformly in the array. There are $O_{q,\mathbf d}(T\log T)$ distinct ordinates in the band by zero counting, so Cauchy–Schwarz gives $\sum|B_\gamma|^2\gg T\|u\|_2^2/\log T$. Division by $|1/2+i\gamma|^2\asymp T^2$ proves (2). Shared zeros and arbitrarily close distinct ordinates are allowed. Coincident copies of the very same conductor and shift must first be combined; subtracting such copies gives an exactly zero signal.

## Two observable directions of overdue change

For every fixed $h\ne0$, set $J_h(y)=G(y+h)-G(y)$. Formula (2) shows that it belongs to $H^s$ exactly when $s<1/2$. This includes $h=\log2$, for which each comparison starts in the next adjacent dyadic band.

Let $P_h^\pm(y)=\int_0^{\log 2} e^{3v/2}(\pm J_h(y+v))_+\,dv$. These are two observable directions of change: compare the two deficits after dividing each by the square root of its own physical time. For each fixed lag the difference of the actual normalized deficits has the preceding limit on translated bands by the packet's explicit formula. For each nonzero lag the mean of $J_h$ is zero while its variance is positive, hence
$$
 M(P_h^+)=M(P_h^-)=\frac{2^{3/2}-1}{3}\,M(|J_h|)>0,
$$
where $M$ denotes logarithmic translation mean. On every such lag $P_h^+-P_h^-$ belongs to $H^s$ precisely for $s<3/2$ since the window multiplier has modulus comparable to $(1+|\gamma|)^{-1}$. In particular at least one of the two nonnegative profiles fails to belong to $H^{3/2}$.

Both positive profiles belong to $H^s$ for every $s<3/2$. For $0<\sigma<1/2$, the seminorm $\int_0^1 \|f(\cdot+u)-f\|_{M,2}^2\,du/u^{1+2\sigma}$ together with the mean-square norm is equivalent to the $H^\sigma$ norm squared. This follows term by term by Parseval, substituting $v=|\gamma|u$; the integral of $|e^{iv}-1|^2/v^{1+2\sigma}$ is finite and positive on $(0,\infty)$. The positive part is 1-Lipschitz, so each clipped contrast inherits every such seminorm. The window multiplier then supplies the additional derivative. An observation of a single directional cost leaves open which direction carries the endpoint divergence; observing both suffices.

The incoming fixed-scale primorial theorem proves positivity by comparing a zero count for an entire transform against the support of an arithmetic square mean. Here the unequal conductors produce the surviving mass at each frequency scale directly. The likelihood theorem at a hypothetical positive totient derivative has a different probability law and supplies no assumption on the zeros. [Primorial variance and strict positivity](../grh_s3_primorial_variance_first_dickman_corner_20261211.md) · [Prime-tail likelihood at a totient derivative](../erdos50_full_prime_tail_likelihood_erdos_20261211.md)
