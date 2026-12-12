# Coherent prime-product packets have a power-law width transfer

For the [complete coherent prime-product witness](https://github.com/eliottcassidy2000/math/commit/f5f6ceb44b7d0e20b75f4a8d105ea4f4d59741c3), put $q_p=1/p$, $\lambda=\sum q_p$, and $\delta=\Pr(\sum_p X_p\ge k)$ for independent Bernoulli$(q_p)$ variables. Let $e_j$ be the elementary symmetric sum in the $q_p$, and define the witness bill
\[
 \beta=\min\left(1,\min_{1\le j\le k}e_j/\binom{k}{j}\right).
\]
There is an absolute constant $C$ such that
\[
                 \beta\le C\delta^{1/360}.
\]
In particular the old exact bound $A(X)\le X\beta$ for **every** cutoff of a delayed complete coherent bank transfers Haar width by a power rather than the logarithmic modulus available from an absolute Berry–Esseen error. The exponent is a safe explicit value, not claimed sharp. The estimate only uses $q_p\le1/2$ in the probabilistic comparison. For any fixed number of disjoint coherent colour quotas one may multiply the packet bills and obtain the same exponent with a colour-count-dependent prefactor. It is not a resolution of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Two elementary regimes

Write $L=\log(1/\delta)$; it suffices to treat $L\ge1500$. If $\lambda\le L/4$, then the probability of exactly $k$ hits is at least
\[
 e_k \prod_p(1-q_p)\ \ge e_k e^{-2\lambda}.
\]
Thus $\beta\le e_k\le e^{-L/2}$.

Else $\lambda>L/4>375$. Write $h=k-\lambda$. For $h\ge6$, take $j=\lfloor h/2\rfloor$. Since $j!\,e_j\le\lambda^j$ and $k-j+1-\lambda\ge h/2$,
\[
 \log\frac{e_j}{\binom{k}{j}}\le
    -j\log\frac{k-j+1}{\lambda}\le -\frac{h^2}{6k}.
\]
If $h>\lambda/2$, this gives $-\log\beta\ge\lambda/36>L/144$. It remains to handle $h\le\lambda/2$, where a high-precision lower bound on the Bernoulli tail matters.

## Tilt to the middle of a tail window

Let $Y=\sum_p X_p$, $h_+=\max(h,0)$, and choose a nonnegative exponential tilt with mean
\[
 \mu=\lambda+h_++3\sqrt\lambda.
\]
To justify its existence, at tilt $\theta$ the means become $q_p(\theta)=e^\theta q_p/[1+(e^\theta-1)q_p]$. For $\theta=\log9$ they are each at least $1.8q_p$ because $q_p\le1/2$, whereas $\mu<1.8\lambda$. For $0\le\theta\le\log9$, all tilted means are at most $0.9$, so the derivative of the tilted mean, the tilted variance, is at least $\lambda/10$. The tilt selected above therefore satisfies
\[
 0\le\theta\le 10(h_++3\sqrt\lambda)/\lambda .
\]
At this tilt the variance is at most $\mu<2\lambda$. By Chebyshev the window $|Y-\mu|\le3\sqrt\lambda$ has tilted probability at least $7/9$, and is contained in $Y\ge k$. Returning to the original distribution on this single window loses at most a factor $\exp[-\theta(h_++6\sqrt\lambda)]$: indeed the likelihood back is $\exp(\log\mathbb E e^{\theta Y}-\theta Y)$, and Jensen gives $\log\mathbb E e^{\theta Y}\ge\theta\lambda$. It follows that
\[
 L\ \le\ \log(9/7)+
       10(h_++3\sqrt\lambda)(h_++6\sqrt\lambda)/\lambda
 \ \le\ 20h_+^2/\lambda+721 .
\]
Since $L\ge1500$, this forces $h=h_+>0$ and $h^2/\lambda\ge L/40$ (in particular $h\ge6$). With $k\le3\lambda/2$, the preceding subset moment estimate gives
\[
 -\log\beta\ge h^2/(9\lambda)\ge L/360 .
\]
Enlarging the absolute prefactor handles $L<1500$. The proof never replaces the small tail by a Gaussian approximation with additive error. It keeps the full exponential cost by putting a fixed-probability window under the tilted law.
