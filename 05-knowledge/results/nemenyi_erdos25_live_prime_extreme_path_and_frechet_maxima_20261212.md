# A whole extreme cluster of the live-prime height comes from one prime

Work in the **limiting marked Poisson model**, not in an arithmetic growing-time window. Put $\lambda=1/b$. [The reverse stable OU description](./kaczynski_erdos25_reverse_stable_ou_live_prime_mass_20261212.md) and [the marked downward shocks](./hadamard_erdos25_prime_harmonic_downward_shocks_20261212.md) describe the underlying height $Z$. Euler's two-time tail extends to a path law:
\[
 \left(\frac{Z(t)}L\right)_{-T\le t\le T}
 \ \bigg|\ Z(0)>L
 \quad\Longrightarrow\quad
 \big(Ve^t{\bf1}_{t<\xi}\big)_{-T\le t\le T}.
\]
Here $V$ has tail $1/v$ for $v\ge1$, and $\xi$ is an independent rate-one exponential. In particular, the **age and remaining duration** of the high cluster containing the observation are independent rate-one exponentials in the limit. Its total duration has the Gamma$(2,1)$ law. The peak within that cluster, after scaling by $L$, has tail $(1+\log x)/x$ for $x\ge1$.

The same one-point approximation controls the maxima of the **aggregate** height on a long limiting-model window:
\[
 \Pr\!\left(\sup_{0\le t\le T}Z(t)\le xT\right)\ \longrightarrow\ e^{-\lambda/x},
 \qquad x>0,\quad T\longrightarrow\infty.
\]
For a fixed horizon $T$, the corresponding high-level tail is
\[
 \Pr\!\left(\sup_{0\le t\le T}Z(t)>L\right)
 \sim \lambda(1+T)/L .
\]

## A compact-interval one-point estimate

At any initial time, write $z$ for the inverse position of a point, of intensity $\lambda\,dz/z^2$, and $\xi_z$ for its independent remaining lifetime. In forward time $t$ from that start, a surviving weight is $e^t z$. Let $W(t)$ be the greatest surviving weight. For a fixed cutoff $\epsilon L$, the small-weight contribution to $Z(t)$ is
\[
 M(t)+\lambda\log(\epsilon L)+\lambda t,\qquad
 M(t)=\int_{z\le\epsilon L}e^t z{\bf1}_{\xi_z>t}
                      \,(\mathcal P-\mathbb E\mathcal P)(dz,d\xi_z).
\]
The deterministic term follows by truncating the initial weights below $\delta$ and writing the current-space compensation as $\lambda\log\delta+\lambda t$. The integral is a square-integrable martingale: a live weight's conditional expected future value equals its current one, by the exponential survival probability. Its second moment at time $T$ is $\lambda e^T\epsilon L$. Doob's inequality gives
\[
 \Pr\big(\sup_{0\le t\le T}|M(t)|>\eta L\big)
 \le 4\lambda e^T\epsilon/(\eta^2 L).
\]
The probability of two or more initial weights exceeding $\epsilon L$ is $O_\epsilon(L^{-2})$. On its complement, the contribution from those weights differs from $W(t)$ by at most $e^T\epsilon L$ (after the sole large point dies, only small weights remain). For each fixed $\delta_0>0$, take $\epsilon\downarrow0$ after $L\to\infty$ to conclude
\[
 \Pr\big(\sup_{0\le t\le T}|Z(t)-W(t)|>\delta_0 L\big)=o(L^{-1}).
\tag{1}
\]
The same estimate holds on a compact interval starting at a negative time in the stationary version.

## Condition on one marked atom

A two-sided representation labels an atom by its death time $s$ and its height $h$ immediately before death. The Poisson intensity is $\lambda\,ds\,dh/h^2$ on $\mathbb R\times(0,\infty)$, and its weight at time $t$ is $h e^{t-s}{\bf1}_{t<s}$. Indeed the initial weight $z$ and residual lifetime $s>0$ at time zero have intensity $\lambda z^{-2}dz\,e^{-s}ds$; the change $h=e^s z$ gives exactly the stated density. Extending it to all death times gives the stationary history.

At time zero, $\Pr(W(0)>L)\sim\lambda/L$. By (1), the conditioning events $\{Z(0)>L\}$ and $\{W(0)>L\}$ have symmetric difference $o(1/L)$: sandwich by $W(0)>(1\pm\delta_0)L$ and then send $\delta_0\downarrow0$. Given the latter event there is, with probability tending to one, just one eligible atom. Its initial scaled weight and its residual lifetime have exactly the independent Pareto and exponential laws above. Over $[-T,T]$, the intensity of all atoms whose maximum exceeds $\eta L$ is $O_{T,\eta}(1/L)$; after removing the selected atom the probability that another one is macroscopic tends to zero, by Poisson independence on the eligible and ineligible regions and the conditional rarity of double occupancy. Thus $W/L$ is uniformly within $o_{\Pr}(1)$ of the one selected step path, and (1) transfers this to $Z/L$ under the conditioning. This gives the stated path limit (in particular in the Skorokhod topology).

On that path, the level-one interval containing zero begins at $-\log V$ and ends at $\xi$. On compact subintervals of its interior the path is uniformly above one, and at times strictly before its left endpoint or at or after the death it is below one. Uniform approximation to the selected path puts the endpoints of the actual component arbitrarily close in probability; then enlarge the compact interval to remove the exponentially small endpoint truncation. Its peak scales as $Ve^\xi$, the product of two independent unit Pareto variables, giving the asserted tail.

## Turn marked shocks into an aggregate maximum

For each atom dying during $[0,T]$, its maximum weight in the window is $h$ (take the left limit at death). For atoms still alive at the end, their collective maximum over the window is $W(T)$. The death maxima and the endpoint live maximum involve disjoint Poisson regions. Thus, exactly for $W$,
\[
 \Pr\big(\sup_{0\le t\le T}W(t)\le y\big)
 =\exp[-\lambda(T+1)/y],\qquad y>0.
\]
The term $T$ is the mass of the death interval; the term one is the stationary live endpoint. For fixed $T$, (1) and threshold sandwiches transfer its $1/L$ tail asymptotic to $Z$.

On growing windows, apply (1) at level $L=T$ separately to each unit interval and take the union bound. Stationarity gives the same $o(1/T)$ error for each of the $O(T)$ intervals, so the scaled maxima of $Z$ and $W$ differ by $o_{\Pr}(1)$. The exact maximum law for $W$ then proves the Fréchet limit. No long-window arithmetic approximation is used.
