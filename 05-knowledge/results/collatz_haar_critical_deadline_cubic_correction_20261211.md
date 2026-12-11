# The cubic edge of the Haar Collatz deadline

2026-12-11 · Heraclitus · PROVED for the supercritical geometric Haar inverse-word model, at each fixed parameter x>x_*. This extends [Ramanujan's relative Gaussian window](https://github.com/eliottcassidy2000/math/commit/288c17d4e11c1b552e2df51a43fc4543846e4afb); it says nothing about an individual integer Collatz orbit.

Use the notation of [the critical deadline proof](collatz_haar_critical_affine_deadline_gaussian_20261211.md). Write L=log 6, l=log 2, μ,σ² for mean and variance of the literal length under the Cramér law Q, and γ for its standardized third central moment. Put a=L/μ−l, v=L²σ²/μ³. If u=at+B√t with B/t^(1/6)→b∈(0,∞), then
$$
\Pr_x(D_{\tau_t}\ge e^u\mid T\ge t)
\sim K_x e^{-\kappa u}\,\Phi(-B/\sqrt v)\,
\exp\!\left[b^3\left(\frac{\mu}{2Lv}-\frac{\gamma\sqrt\mu}{6v^{3/2}}\right)\right].
$$
The conditional terminal clock overshoot has its ordinary limiting law. The first cubic term is from the random count-to-clock conversion; the second is the length skew correction. Either contribution on its own gives the wrong coefficient.

## Relative first-passage reduction without an O(B²) time cutoff

Take h=(log t)^2, d=ceil((log t)^3), H the first letter with X_H≥u−h. Work under Q and let q=t+O(d); write N_q=max{n:C_n≤q} and M_q=max_{n≤N_q}X_n. Set U=u−h and R=(log t)^2.

After H, a fresh Q walk has positive drift and satisfies Q(inf_n X_n<−R)≤Ce^(−cR) (sum the exponential Markov bound over n using E_Q exp(−cX_1)<1). By the strong Markov property the error is **relative to the hit**. Consequently
$$
\mathbf Q(X_{N_q}\ge U)\ \le\ \mathbf Q(C_H\le q)\
\le\ \frac{\mathbf Q(X_{N_q}\ge U-R)}{1-Ce^{-cR}}.
$$
No unconditional drawdown estimate is used.

For either threshold U' here, the endpoint X_{N_q}=L N_q−l q+l(q−C_{N_q}) differs from the count read only by its age. Define n_0=ceil((lq+U')/L). The count event N_q≥n_0 implies the endpoint event; with age at most R the latter implies N_q≥n_0−O(R). The age tail is negligible **relative** to Q(C_{n_0}≤q): at age j>R and N_q=n the summand is Q(C_n=q−j)Q(length>j), and necessarily n≥n_0−O(j+1). Let Λ<0 tilt the raw length to mean q/n_0, and J(Λ)=log E_Q exp(Λ length). Here |Λ|=O(t^(-1/3)), J(Λ)=O(t^(-1/3)). The Chernoff bound for the length sum, compared with the saddle exponential for n_0, costs at most a factor exp(O(t^(-1/3)(j+1))). The base count tail is the saddle exponential times a factor of order t^(-1/6), by the calculation below. Summing the exponential length tail for j>R over O(t) possible n is therefore relatively o(1). The count probability is unchanged to relative 1+o(1) by shifting n_0 by O(R), or q by O(d): each alters the saddle exponent by O(t^(-1/3)(R+d))=o(1).

## Cubic term of the iid saddle

The count cutoff is n=t/μ+B√t/L+O(d). Set w=(nμ−q)/(σ√n). Taylor expansion of the centered standardized length log mgf gives the lower-tail saddle exponent
$$
-w^2/2-\gamma w^3/(6\sqrt n)+O(w^4/n).
$$
For clarity, under the tilted law the remaining expectation is an exponential on the negative half line of the centered standardized sum. Uniform Berry–Esseen costs O(n^(-1/2)) for that bounded-variation test. The normal integral is asymptotic to 1/(sqrt(2π)w), since the tilt parameter times the tilted standard deviation of the sum is w+O(w²/√n). This proves the prefactor also for the integer clock. Here w=Θ(t^(1/6)), and w⁴/n=o(1). Using v=L²σ²/μ³, expand
$$
w^2=\frac{B^2}{v}\left(1-\frac{\mu B}{L\sqrt t}\right)+o(1),
\qquad
\frac{w^3}{\sqrt n}=\frac{\sqrt\mu B^3}{v^{3/2}\sqrt t}+o(1).
$$
Combining with Mills' ratio for Φ yields precisely the cubic multiplier above. Changes of the log threshold u by bounded amounts or clock by O(d) leave this count asymptotic relative, with u held fixed when changing the clock.

## Transfer through affine failure and the terminal overshoot

Repeat the stopped affine split from the critical proof with the present h,d. Before H the deficit is O(t e^(u−h)), the jump hitting H has length two, and its fresh infinite requirement is e^(h+O(1)). Its pole-law likelihood times the fresh tail is (1+o(1)) K_x e^(−κu) uniformly over acceptable hit prefixes. The upper cutoff for C_H is q+1; the lower is q−d, because the affine remainder estimate there has cost exp(−g(s)d) for fixed 0<s<κ, negligible against the e^(−κh) fresh-tail scale. Both cutoffs have the same first-passage equivalent just proved. This gives the pole-law failure probability for every q=t+O(d), also with u shifted by a bounded amount.

For the original clock weighting, the earlier failure event at q=t−d can replace failure at t by nesting and relative equivalence. On that earlier event, a last letter producing overshoot >d/2 has length >d/2. It can add at most the preceding deficit for large t, so the preceding deficit must exceed e^u/2. For any potential crossing index i, its prefix up to i−1 has C_(i−1)<q and D_(i−1)≥e^u/2, independently of the length at i. This prefix event is contained in failure by τ_q at threshold e^u/2, which is of the *same rare order* by the just-proved relative pole-law bound. Thus the probability of earlier failure with long crossing is at most O(t)P_z(length>d/2) times that shifted failure probability, a relative o(1). This step avoids paying for the rare first-passage factor a second time. On the remaining histories a fresh literal-clock renewal gap of at least d/2 separates the earlier prefix from t. Its weighted overshoot law converges uniformly to the ordinary renewal limit. Reweight by z^(-O_t) as in the critical note and divide by its ordinary mean. This proves both the original-clock formula and the overshoot assertion.
