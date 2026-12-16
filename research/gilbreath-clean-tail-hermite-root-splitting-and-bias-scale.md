# The late clean-tail root threshold has a Hermite limit

The [exact bias boundary](https://github.com/eliottcassidy2000/math/blob/f7294105b7101d6fd5784d08f4a26fa304efd9c1/research/gilbreath-normalized-clean-tail-exact-root-repair-boundary.md) uses the shallowest negative well of the normalized all-live polynomial. If the clean tail begins very far out, that polynomial tends to $(1+x)^m$, so looking at its coefficients directly hides the shrinking wells. The correct magnification gives the monic probabilists' **Hermite polynomial** and an exact leading bias constant in every fixed degree.

## Blow up the coalescing roots

For a family of infinite clean banks, let $h_i=1/a_i$, $S_k=\sum_i h_i^k$, $\epsilon=\sqrt{S_2}$, and $h_{\max}=\sup_i h_i$. Assume $\epsilon\to0$ and $h_{\max}/\epsilon\to0$. The normalized all-live polynomial is
$$
H(x)=\sum_{j=0}^m\binom mj
\prod_i \frac{1-jh_i}{(1-h_i)^j}\,x^j .
$$
For every fixed $m$,
$$
\epsilon^{-m} H(-1+\epsilon t)\longrightarrow
\operatorname{He}_m(t)=\exp(-\partial_t^2/2)t^m
$$
coefficientwise, including all derivatives. In particular the roots are $-1+\epsilon(r_j+o(1))$, where $r_j$ are the $m$ distinct real zeros of $\operatorname{He}_m$.

**Proof.** On polynomials of degree at most $m$, let $D=x\partial_x$. The diagonal multiplier at $x^j$ is the exponential of
$$
-\sum_{k\ge2}\frac{S_k}{k}(j^k-j).
$$
Thus $H$ is obtained by applying that same operator with $D$ in place of $j$ to $(1+x)^m$. Under $x=-1+\epsilon t$, the input becomes $\epsilon^m t^m$ and $D$ becomes $D_\epsilon=(-1/\epsilon+t)\partial_t$. The order-two term tends to $-\partial_t^2/2$, because $\epsilon D_\epsilon\to-\partial_t$. All higher terms tend to zero together: in any fixed coefficient norm $\|D_\epsilon\|\le C_m/\epsilon$, while $S_k\le \epsilon^2 h_{\max}^{\,k-2}$. For sufficiently small $h_{\max}/\epsilon$ this bounds their sum by a convergent geometric series of size $O_m(h_{\max}/\epsilon)$. Matrix exponentiation is continuous in this finite-dimensional space. The limiting polynomial is the probabilists' Hermite polynomial, with simple real zeros by its Gaussian orthogonality (see the [Hermite normalization and orthogonality table](https://dlmf.nist.gov/18.3)).

## Sharp leading constant for the bias

Let $b_m$ be the smallest positive depth of a negative local minimum of $\operatorname{He}_m$ between its roots. Its critical points are simple, since $\operatorname{He}_m'=m\operatorname{He}_{m-1}$. The coalescence result gives depth $b_m\epsilon^m(1+o(1))$ for the shallowest well of $H$. By the strict bias threshold, if $q_*(Y)$ is the critical all-live mass for the clean tail starting above a prime cutoff $Y$, then
$$
1-q_*(Y)\ \sim\ \frac{b_m}{(Y\log Y)^{m/2}}
$$
for $m\ge2$ fixed. Indeed for $a_p=p-L$ with fixed $L$, the [prime number theorem](https://dlmf.nist.gov/27.12) and partial summation give $S_2(Y)\sim1/(Y\log Y)$, while $h_{\max}=O(1/Y)$ ensures diffuseness. At the exact threshold no finite cutoff factors, as in the source theorem.

The constant is $b_2=1$, $b_3=2$, $b_4=6$. More generally the shallowest negative minimum is the one nearest the origin among negative minima. To see this, if $y=\operatorname{He}_m$, its differential equation gives
$$
\frac{d}{dt}\left(y^2+\frac{(y')^2}{m}\right)=\frac{2t}{m}(y')^2.
$$
Thus the absolute heights of successive extrema strictly increase as they move away from zero on either side (use the parity of $y$). For $m\equiv2\bmod4$ the central extremum is already a negative minimum, and $b_m=m!/(2^{m/2}(m/2)!)$. The limit concerns the count and its critical bias, not the independence of physical sites or the primality of any endpoint.


## First skew correction for prime tails

At fixed degree and for primes above $Y$ with $a_p=p-L$, put $\eta=S_3/(3\epsilon^3)$. Partial summation gives $S_3\sim 1/(2Y^2\log Y)$; hence $\eta\sim \frac16\sqrt{\log Y/Y}$, whereas $\epsilon=o(\eta)$. Keeping the cubic term in the same matrix expansion gives
$$
\epsilon^{-m}H(-1+\epsilon t)
 =\operatorname{He}_m(t)+\eta\operatorname{He}_m'''(t)+o(\eta).
$$
Indeed the cubic leading part is $+\eta\partial_t^3$ because $D_\epsilon$ has leading term $-\partial_t/\epsilon$. Terms of order at least four have norm $O_m((h_{\max}/\epsilon)^2)=o(\eta)$ on this prime tail. The lower-order parts of the quadratic operator are $O_m(\epsilon)$, also $o(\eta)$. The leading two differential operators commute, so expanding their exponential on $t^m$ yields the stated correction.

At a negative Hermite minimum $c$, the differential equation gives $\operatorname{He}_m'''(c)=c\operatorname{He}_m''(c)=-mc\operatorname{He}_m(c)$. The critical value changes by $\eta\operatorname{He}_m'''(c)+o(\eta)$; moving the minimizer contributes only at second order because the first derivative vanishes there. For $m\equiv0\bmod4$, the two closest negative wells are at $\pm c$ with $c>0$ and equal leading depth $b_m$. The skew term **selects the positive well** as the shallower one: its normalized depth is $b_m(1-mc\eta+o(\eta))$, while the negative well has depth $b_m(1+mc\eta+o(\eta))$. In contrast the central well for $m\equiv2\bmod4$ has zero first skew correction. This is a finite-index asymmetry invisible in the symmetric Hermite limit.
