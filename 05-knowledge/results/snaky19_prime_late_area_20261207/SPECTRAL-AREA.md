# The fixed-clock overdue area has a bounded almost-periodic profile

Fix an admissible pair in the repo’s Dirichlet transport criterion, with $q=18480N$ and $d$ a prime congruent to $q/2-1\bmod q$. Put
$$
 \mu(t)=\sum_{\substack{n\le t\\n\equiv1\bmod q}}\Lambda(n)(1-(n/d)),
 \quad F(t)=t/\varphi(q)-\mu(t),
 \quad D(Z)=\int_Z^{2Z}F(t)_+\,dt .
$$
Write $x_+=\max(x,0)$. In the monotone mass matching this is precisely the sum of mass times overdue time *accruing inside the band*, with earlier and later bands retaining their portions of a long wait. [Existing transport equivalence](../grh_vitali_late_transport_atlas_20261208/README.md)

**PROVED using CITED Dirichlet GRH.** For each fixed pair, $D(Z)\ll_{q,d} Z^{3/2}$ for $Z\ge2$. More precisely there is a bounded, nonnegative Bohr almost-periodic function $P_{q,d}$ on the real line such that
$$
 \frac{D(Z)}{Z^{3/2}}=P_{q,d}(\log Z)+O_{q,d}\big((1+\log Z)/\sqrt Z\big).
$$
Here almost periodic means a uniform limit of trigonometric polynomials. Both the cost bound and its profile keep their dependence on the fixed clocks. The arithmetic input is the critical-line location of the zeros of the finitely many Dirichlet functions below. The verification record for that input is external. The repository’s converse shows what a proof independent of the critical-line input of the bound for all admissible pairs would imply. [Sutherland’s verification record](https://math.mit.edu/~drew/shortgrh/) · [Related logarithmic limiting-distribution theorems, Akbary–Ng–Shahabi](https://www.cs.uleth.ca/~akbary/limitingdistributionFINALQJM.pdf)

## A local Gram estimate for the zero frequencies

Write $\psi_\chi(t)=\sum_{n\le t}\Lambda(n)\chi(n)$ and $\xi_d(n)=(n/d)$. Expanding the residue indicator gives the exact character sum
$$
 \mu(t)=\varphi(q)^{-1}\sum_{\chi\bmod q}
             \big(\psi_\chi(t)-\psi_{\chi\xi_d}(t)\big).
$$
Since $d\nmid q$, every twist has a nontrivial component at $d$. The sole principal pole is the untwisted principal character, with precisely the coefficient of expected mass. Inducing each character from its primitive character changes its prime-power sum by $O_{q,d}(\log(2t))$, since only the finitely many conductor primes enter. In the primitive explicit formula the logarithmic and trivial-zero terms are $O_{q,d}(1+\log t)$ for $t\ge2$. Thus for almost every $u\ge\log2$,
$$
 e^{-u/2}F(e^u)=G(u)+O_{q,d}\big((1+u)e^{-u/2}\big),\qquad
 G(u)=\sum_\gamma c_\gamma e^{i\gamma u}.
$$
Use symmetric height truncation; at jumps either half-weight or one-sided conventions give the same integrals. Each occurrence of $\rho=1/2+i\gamma$ contributes $\pm1/(\varphi(q)\rho)$ with multiplicity, positive in the untwisted sum and negative in the twist. Combine occurrences with the same ordinate, include central zeros, and pair conjugates. The locally square-integrable series is real. This uses the classical symmetric explicit formula and its unit-interval zero count, including multiplicity. [Montgomery–Vaughan, chapter 12](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/16.0_pp_397_418_Explicit_formulae.pdf) · [Notes on Davenport, explicit formula for Dirichlet characters](https://w3.impa.br/~goncalves/NotesDavenport.pdf)

Here is the estimate that saves the logarithms of the pointwise triangle bound. Put $b_j=\sum_{\gamma\in[j,j+1)}|c_\gamma|$. The unit-interval zero count gives $b_j\ll_{q,d}\log(2+|j|)/(1+|j|)$. Set $L=\log2$ and choose a nonnegative smooth compactly supported $W$ majorizing 1 on $[0,L]$. For any finite union or selection of zero frequencies, expand the integral of the squared polynomial against $W(v)\,dv$ after translating by $y$. Integration by parts bounds each entry of the Gram matrix by $C_W(1+|j-k|)^{-2}$ for the two frequency blocks. Hence uniformly in $y$,
$$
 \int_0^L\Big|\sum_{\gamma}c_\gamma e^{i\gamma(y+v)}\Big|^2\,dv
 \ \le\ C\sum_{j,k}\frac{b_j b_k}{(1+|j-k|)^2}
 \ \ll\ \sum_j b_j^2 .
$$
The last step follows from $2b_j b_k\le b_j^2+b_k^2$. Applying the same inequality to tails gives local $L^2$ error, uniformly over all translations, of $O_{q,d}(\log(2T)/\sqrt T)$ for $|\gamma|>T$, $T\ge2$. This constructs the locally square-integrable limit and identifies it with the symmetric explicit formula by subsequential almost-everywhere convergence. It also yields $\int_Z^{2Z}|F(t)|^2dt\ll_{q,d}Z^2$. Cauchy–Schwarz now proves the area bound.

Define
$$
 P(y)=\int_0^L e^{3v/2}\,G(y+v)_+\,dv .
$$
For the height-$T$ sum this is a continuous function on the finite torus of zero phases, evaluated along a one-parameter orbit; approximate it uniformly on the compact torus by trigonometric polynomials. The positive-part map is 1-Lipschitz, so the integral changes by $O_{q,d}(\log(2T)/\sqrt T)$ uniformly in $y$. The limit is therefore Bohr almost periodic. The substitution $t=Ze^v$ in $D(Z)$ proves the claimed error estimate. The normalized cost consequently has a limiting distribution under uniform averaging in $\log Z$, given by the pushforward of Haar probability on the closure of the phase orbit (or its almost-periodic compactification). No independence of zero phases is needed.

## Which overdue mass carries the cost?

**PROVED.** In the monotone matching assign rank $u$ deadline $a(u)=\varphi(q)u$ and receipt time $b(u)=\inf\{t:\mu(t)\ge u\}$. For any $h>0$, the total rank-time inside the band already at least $h$ overdue is
$$
 \int_Z^{2Z}\!\!\operatorname{mass}\{a(u)\le t-h,\ b(u)>t\}\,dt
 =\int_Z^{2Z}\big(F(t)-h/\varphi(q)\big)_+\,dt
 \ll_{q,d}\min\{Z^{3/2},\,\varphi(q) Z^2/h\}.
$$
Indeed these ranks run from $\mu(t)$ up to $(t-h)/\varphi(q)$ when this interval is nonempty. Apply $(x-b)_+\le x^2/(4b)$ to the local square estimate. For $h=A\sqrt Z$ the remaining old-debt cost is $O_{q,d}(Z^{3/2}/A)$.

**PROVED.** Replacing receipts by prime-only receipts preserves the normalized profile. At $p\ne d$, even powers vanish because the quadratic symbol is 1. The entire possible ramified contribution has size $O(\log(2t))$. For odd powers of degree at least three the base is at most $t^{1/3}$ and the total log-weight per base is at most $2\log t$. Thus the change to $D(Z)$ is $O(Z^{4/3}\log(2Z))$. This is the reason a constant square bias does not enter this profile.

For a finite vector of fixed clocks the same argument works componentwise with a column $c_\gamma$ over the clocks for each common ordinate. In particular the logarithmic mean of $G(y)G(y)^*$ is the positive-semidefinite matrix $\sum_\gamma c_\gamma c_\gamma^*$, interpreted through the uniform local-square estimates above. Finite truncations prove the formula by orthogonality under long translation averages; tails pass by Cauchy–Schwarz. The shared-frequency columns record genuine dependencies. A tensor product of independent sign labels cannot determine the temporal deficit in the constant-label coordinate. [What averaging prime conductors proves](INFORMATION.md) · [An explicit Snaky–Collatz tensor at 19](SNAKY.md)

## A stretched-exponential age tail and the price of selecting observation times

**PROVED with the same cited fixed-clock input.** Let $m_Z$ be uniform probability on $[Z,2Z]$, and put $Y(t)=|F(t)|/\sqrt Z$. There are positive constants $C,c$ depending on the fixed clock such that, simultaneously for every $Z\ge2$ and $A\ge0$,
$$
 m_Z\{Y>A\}\le C e^{-c\sqrt A},\qquad
 \int_Z^{2Z}\big(F(t)-A\sqrt Z/\varphi(q)\big)_+\,dt
     \le C Z^{3/2}e^{-c\sqrt A}.
$$
The second bound counts only mass whose elapsed lateness is already at least $A\sqrt Z$. In particular every fixed power of scaled age has a uniform time-integrated bound.

The sum of the absolute zero coefficients up to height $T$ is $O_{q,d}((1+\log T)^2)$ by the unit-interval count above. All remaining frequencies together have local mean square $O_{q,d}(\log^2(2T)/T)$, uniformly in the location of the band. The change between uniform time and uniform log time has bounded density ratio on a dyadic band; $\sqrt{t/Z}\le\sqrt2$ and the normalized explicit-formula remainder is bounded. For large $A$ take $T=\exp(\eta\sqrt A)$, with $\eta>0$ small enough to bound the low frequencies and the remainder by $A/2$. Chebyshev's inequality on the tail gives the first display after adjusting constants. For bounded $A$ enlarge $C$. Integrating the probability bound over levels above $A/\varphi(q)$ proves the second inequality, absorbing the polynomial factor into a smaller positive $c$.

This yields an information estimate on *time* even when the choice of times depends on other tensors or on the full receipts. If $E$ is any measurable fraction $0<\alpha\le1$ of the band, then
$$
 \int_E |F(t)|\,dt \le C Z^{3/2}\alpha(1+\log(1/\alpha))^2 .
$$
Indeed integrate the lesser of $\alpha$ and the tail bound for $Y$. Equivalently the decreasing rearrangement satisfies $Y^*(s)\le C(1+\log(1/s))^2$. For a general reweighting density $r\ge0$ with $\int r\,dm_Z=1$, one has
$$
 \int rY\,dm_Z\le C\left(1+\int r(\log_+r)^2\,dm_Z\right).
$$
To see this, first integrate the tail to get $\int e^{c'\sqrt Y}\,dm_Z\le C$ at a smaller $c'>0$. Split the band according to $\log_+r\ge c'\sqrt Y/2$. On that set use $rY\le4r(\log_+r)^2/(c')^2$; on its complement $rY\le Y e^{c'\sqrt Y/2}\ll e^{c'\sqrt Y}$. This displays the precise density penalty supplied by the spectral regularity. For a joint law on time and extra labels one applies the bound to its time marginal, so dependence of the event on Collatz, a board position or a second clock is unrestricted. A conditional selection at joint probability $\alpha$ has time marginal density at most $1/\alpha$, giving the same squared-log penalty. These are upper bounds; their optimal tail exponent for the prime clock is open.

## Recovering instantaneous debt from one multiplicative window

**PROVED.** A dyadic band smooths the normalized positive-debt signal by exactly one derivative. Knowledge of its profile at every starting scale determines that signal, including all of its Bohr frequencies. More precisely let $L=\log2$, $a=3/2$, and let $g(y)=G(y)_+$ in the locally square-integrable translation norm $\|g\|_{S^2}=\sup_x (\int_x^{x+L}|g|^2)^{1/2}$. The previous Gram estimate places $g$ in the closure, for this norm, of trigonometric polynomials: the truncated positive part is uniformly almost periodic, and the positive part is Lipschitz. Put $P(y)=\int_0^L e^{av}g(y+v)\,dv$. Then almost everywhere
$$
 P'(y)+aP(y)=e^{aL}g(y+L)-g(y),\qquad
 g(y)=\sum_{j=1}^{\infty}e^{-ajL}(P'+aP)(y-jL).
$$
The first identity follows by differentiating an integral with moving endpoints. Substitution at $y-L$ and iteration leave a remainder bounded in $S^2$ by $e^{-anL}\|g\|_{S^2}$ after $n$ terms. Thus the inverse is continuous when the observed profile and its first derivative are controlled in $S^2$. On a frequency $\gamma$, the forward multiplier is $(e^{(a+i\gamma)L}-1)/(a+i\gamma)$; its magnitude lies between $(e^{aL}-1)/\sqrt{a^2+\gamma^2}$ and $(e^{aL}+1)/\sqrt{a^2+\gamma^2}$. It never vanishes. These identities concern the limiting profile. Uniform approximation to the measured area alone gives no control of the derivative of its error.

The statement also has an exact counterpart before taking the scale limit. For any locally integrable receipt deficit put $f(t)=F(t)_+$ and $D(t)=\int_t^{2t} f(u)\,du$. Then $D'(t)=2f(2t)-f(t)$ almost everywhere. If $f$ is bounded near zero, as for the given clock, the finite reconstruction $\sum_{j=1}^n 2^{-j}D'(t/2^j)$ differs from $f(t)$ by precisely $2^{-n}f(t/2^n)$ almost everywhere. This recovers the *amount* overdue at that time; individual overdue ranks require the mass matching as well.

**PROVED for a finite vector of fixed clocks.** Write $\mathbf G$ for their joint limiting signal and consider the normalized thresholded band profiles for $g_{v,c}(y)=(v\cdot\mathbf G(y)-c)_+$, with any real projection $v$ and threshold $c$. The preceding construction applies to each by its Lipschitz property. Even the **logarithmic means** of these profiles, when available for every rational $v$ and $c$, determine the joint single-time law of $\mathbf G$. Indeed each mean is $((e^{aL}-1)/a)\mathbb E[(v\cdot\mathbf G-c)_+]$, by translation invariance of the almost-periodic mean. The right derivative in $c$ of this convex, 1-Lipschitz transform is $-\Pr(v\cdot\mathbf G>c)$. Continuity fills the rational thresholds, and the characteristic function on rational directions determines the joint law by continuity. The joint law itself exists by the uniform local-square approximation to the finite-frequency vectors, or equivalently by their representatives on the compact phase group. Measurements of a single unsigned cost need not distinguish the clocks; varying the projection and threshold identifies their dependence. This is a reconstruction from a family of time-sensitive transport measurements.
