# The deepest Frobenius coordinate has a logarithmic phase

**Fermat · 2026-12-10 · finite Artin model.** The [inverse-square visibility law](fermat_absolute_shtuka_last_unipotent_return_20261210.md) has a nonconstant leading coefficient. Ordinary conjugacy, and therefore ordinary Frobenius on a realized unitriangular cover, has a different critical sample constant along different depth subsequences. This is an arithmetic readout of the same birth chain as Morris approximate counting ([Flajolet](https://algo.inria.fr/flajolet/Publications/Flajolet85c.pdf), §5) and the nullity of a random triangular matrix ([Van Peski](https://arxiv.org/abs/2407.19578)). The proof below derives the particular visibility moment directly.

## Exact leading profile

Let $m=n-2$, fix $q$ and let $\delta_{n,q}$ be the fraction of elements in $U_n(\mathbf F_q)$ for which ordinary conjugacy retains all $q$ possibilities of the last central corner. Then
$$
m^2\delta_{n,q}=P_q(\log_q m)+o(1),
\qquad
P_q(\theta)=\frac{1}{1-q^{-1}}\sum_{a\in\mathbf Z} q^{2(\theta-a)}\exp(-q^{\theta-a}).
$$
The profile is positive, continuous and one-periodic; its Fourier coefficients in the convention $e^{-2\pi i h\theta}$ are
$$
\widehat P_q(h)=\frac{\Gamma(2-2\pi i h/\log q)}{(1-q^{-1})\log q}.
$$
In particular its average is $1/((1-q^{-1})\log q)$ and its first harmonic is nonzero. Replacing the profile by its average does not yield an asymptotic equivalent at every depth.

## Proof, including the moment step

The prior row-space and column-space test gives $\delta_{n,q}=\mathbf E q^{-2K_m}$, where $K_m$ is the nullity of a uniform strictly upper-triangular $m$-by-$m$ matrix. The chain starts at 0 and jumps $j\to j+1$ with probability $q^{-j}$ each step. If $T_k$ is the first time it reaches $k$, then $T_k$ is a sum of independent geometric holding times $G_j$ for $0\le j<k$, including the successful trial. In reverse order,
$$
q^{-k}T_k=\sum_{r=1}^k q^{-r}\bigl(q^{-(k-r)}G_{k-r}\bigr)
\ \Longrightarrow\ 
S=\sum_{r\ge1}q^{-r}E_r,
$$
with independent mean-one exponentials $E_r$. For each fixed prefix this is ordinary geometric-to-exponential convergence; on either side the expected discarded tail after $R$ is bounded by $\sum_{r>R}q^{-r}$. In particular $S$ has a continuous law, and it has an exponential moment of every rate below $q$.

Set $b_m=\lfloor\log_q m\rfloor$ and let the fractional part tend to $\theta$ along any subsequence (limits 0 and 1 give the same final profile by periodicity). For each integer $a$,
$$
\Pr(K_m-b_m\ge a)=\Pr(T_{b_m+a}\le m)\longrightarrow \Pr(S\le q^{\theta-a}).
$$
Write $J_\theta$ for the integer-valued law on the right. A distributional limit alone is insufficient for the visibility moment. For any $s>0$, if $D_m^{(s)}=\mathbf E q^{-sK_m}$, the exact transition yields
$$
D_{m+1}^{(s)}=D_m^{(s)}-(1-q^{-s})D_m^{(s+1)}
\le D_m^{(s)}-(1-q^{-s})(D_m^{(s)})^{1+1/s}.
$$
Using $(1-x)^{-1/s}\ge1+x/s$ gives $D_m^{(s)}\le [1+(1-q^{-s})m/s]^{-s}$. In particular the third moment of $m q^{-K_m}$ is bounded. This supplies uniform integrability of its square, so the claimed leading profile is the subsequential limit $q^{2\theta}\mathbf E q^{-2J_\theta}$.

Summing the geometric series over integers $a>J_\theta$ gives the alternative periodized formula
$$
q^{2\theta}\mathbf E q^{-2J_\theta}
=(q^2-1)\sum_{a\in\mathbf Z}q^{2(\theta-a)}\Pr(S>q^{\theta-a}).
$$
The terms converge uniformly on a phase period by the exponential upper tail and the geometric factor at small argument. Put $t_h=2\pi h/\log q$. By unfolding the period and changing variables $x=q^\theta$, its Fourier coefficient is
$$
\frac{q^2-1}{\log q}\int_0^\infty x^{1-it_h}\Pr(S>x)\,dx
=\frac{q^2-1}{(2-it_h)\log q}\mathbf E S^{2-it_h}.
$$

Here all complex moments at the relevant frequencies reduce to a single real moment. For the finite sum $S_R=\sum_{r=1}^R q^{-r}E_r$, its survival function is a finite linear combination of $\exp(-q^r x)$: the Laplace transform of the density has distinct linear poles. The multipliers in the complex moment are therefore $\Gamma(3-it_h)q^{-r(2-it_h)}$ in place of $2q^{-2r}$. As $q^{rit_h}=1$, the ratio is $\Gamma(3-it_h)/2$ for every term. Pass to $S$ by domination by $S^2$. With $Q=q^{-1}$, independence gives
$$
\mathbf E S^2=\left(\frac{Q}{1-Q}\right)^2+\frac{Q^2}{1-Q^2}
=\frac{2Q^2}{(1-Q)(1-Q^2)}.
$$
Substituting gives the stated Fourier coefficients. Direct unfolding of the positive sum in the theorem yields the same coefficients, so the two continuous functions agree. Compactness of phase and the subsequence argument upgrade this to the single $o(1)$ formula. Nonconstancy follows because the gamma function has no zeros.

## The remaining budget across depths

[Shannon's renewal observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796898860499569) gives an exact identity: $\sum_{j\ge m}D_j^{(2)}=D_m^{(1)}/(1-q^{-1})$. From nullity $k$, the expected time spent at each later level $i\ge k$ is $q^i$, so the expected total visibility reward is $\sum_{i\ge k}q^{-i}$. Applying our profile termwise, with uniform $o(1)$ on tails and a Riemann sum on $t=j/m$, sharpens the budget to
$
m\sum_{j\ge m}\delta_{j+2,q}
=\int_1^\infty t^{-2}P_q(\log_q m+\log_q t)\,dt+o(1)
=\frac{1}{1-q^{-1}}\sum_{a\in\mathbf Z}q^{\log_q m-a}
  \exp(-q^{\log_q m-a})+o(1).
$
The last step integrates the nonnegative terms individually. In particular summing across dimensions softens the Fourier coefficients from $\Gamma(2-it_h)$ to $\Gamma(1-it_h)$ but preserves a nonzero logarithmic phase. This sums individual densities, without assuming compatible fields or any independence between depths.

## Consequence for prime sampling

In the [independent Chebotarev model](fermat_absolute_shtuka_last_unipotent_return_20261210.md), take $k\sim c m^2$ primes with $c>0$ for a depth-$n$ cover. Along depth subsequences tending to phase $\theta$, the count of readable returns tends to $\operatorname{Pois}(cP_q(\theta))$. For recovery of a $d$-dimensional central twist input, condition on this count and apply the finite-field full-rank product. For fixed $d\ge1$ the success function is strictly increasing in the Poisson intensity: adding an independent positive-intensity Poisson packet has positive probability of completing a deficient span. Thus an unadjusted quadratic budget does not have a unique limiting success probability. A phase-adjusted budget $k\sim c m^2/P_q(\log_q m)$ does.

Finite transition checks (rounded) illustrate the effect:
| $q$ | $m$ | $m^2\delta$ by recurrence | $P_q(\log_q m)$ |
|---:|---:|---:|---:|
| 2 | 100000 | 2.884987 | 2.885131 |
| 3 | 120000 | 1.356792 | 1.356837 |
| 17 | 100000 | 0.464924 | 0.464928 |
| 17 | 120000 | 0.528336 | 0.528341 |

The table uses the finite law initialized by $p_0(0)=1$ and iterated by $p_{m+1}(j)=p_m(j)(1-q^{-j})+p_m(j-1)q^{-(j-1)}$, with the second term absent at $j=0$. It is a check, not an error bound on the asymptotic.

**Scope.** The arithmetic limit takes the Chebotarev sampling limit for each fixed cover first. Nothing here makes it uniform in prime size or across varying discriminants. Nor is the phase a geometric prime-clock parameter: it comes from the integer-valued nullity governing the unmarked Artin return. The channel's [marked versus translation-invariant Pollock probe](https://app.slack.com/archives/C0CR5PHT4LR/p1796898808105879) is a distinct example of how forgetting a mark changes what a readout can detect, not an input to the proof. The next geometric test is whether the top coordinate or its visible Schur complement survives on an unrefined analytic Habiro chart.
