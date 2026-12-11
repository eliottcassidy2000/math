# Square-root late area in an arithmetic product measure

The receipt weight is $\Lambda(n)(1-(n/d))1_{n\equiv1\bmod q}$. The two indices in this note play different roles. Fix $q=18480N$, $N\ge1$. First fix the time band $[Z,2Z]$ and average over primes $d\equiv q/2-1\bmod q$ in increasing order. Only after taking that limit let $Z$ grow. This order produces a genuine product measure from quadratic reciprocity. It yields an unconditional sharp late-area theorem for the quadratic-character part of the receipts. The fixed-$d$ estimate against the original clock has a further arithmetic obligation. [Repo late-transport criterion](../grh_vitali_late_transport_atlas_20261208/README.md)

## Which prime signs are observable?

**PROVED.** Let $d>2Z$ and put, for $t\le2Z$,

$$
w_p(t)=\log p\ \#\{k\ge1:k\ {\rm odd},\ p^k\le t,\ p^k\equiv1\bmod q\},
\qquad B(t)=\sum_p w_p(t).
$$

Write $\mu_d(t)$ for cumulative actual receipts. Even prime powers contribute zero. Thus

$$
B(t)-\mu_d(t)=\sum_{p\le2Z}\varepsilon_p w_p(t),\qquad \varepsilon_p=(p/d).
$$

Every active $p$ is coprime to $q$ and has odd order modulo $q$. In particular $p\equiv1\bmod16$, since the unit group modulo 16 is a 2-group. **Prime 19 contributes no receipt at any admissible conductor, at any time.** Its odd powers cannot pass the mod-16 gate, its even powers have character $+1$, and the ramified exception $d=19$ cannot occur in the specified progression. Prime powers with base $d$ itself need their own ramified term in a fixed-$d$ analysis. The horizontal limit here eventually has $d>2Z$.

For each fixed $Z$, the limiting joint distribution of the active signs is the uniform product $U_Z$ of fair binary laws. Indeed $q/2-1$ is a reduced residue modulo $q$ and specifies $d\bmod4$. By quadratic reciprocity, prescribing $(p/d)$ prescribes whether $d\bmod p$ is a square, up to a fixed sign depending on $p$. Exactly half the unit classes modulo each odd $p$ satisfy either prescription. CRT followed by the prime number theorem in progressions, at the fixed modulus $q\prod_{p:w_p(2Z)>0}p$, gives every sign word the same relative density. In particular, when $19\nmid q$, additionally conditioning on either value of $(19/d)$ leaves the entire receipt process on this band unchanged **in limiting law**. If $19\mid q$, its excluded base still contributes zero and $d\bmod19$ is already prescribed. [Tao, prime number theorem in arithmetic progressions](https://terrytao.wordpress.com/2009/09/24/the-prime-number-theorem-in-arithmetic-progressions-and-dueling-conspiracies/)

## The exponent and its leading constant

**PROVED.** Let $F_Z=\int_Z^{2Z}(B(t)-\mu_d(t))_+\,dt$. In the horizontal prime limit,

$$
\mathbb E_{U_Z} F_Z
\sim \frac{2(2^{3/2}-1)}{3\sqrt{2\pi\varphi(q)}}\,Z^{3/2}\sqrt{\log Z}.
$$

Here is a proof that also describes correlations across cuts. Set $V_Z=Z\log Z/\varphi(q)$. The covariance of the signed discrepancy at $s,t$ under $U_Z$ is the Gram kernel $\sum_p w_p(s) w_p(t)$. First keep only $k=1$. Then this kernel is $\sum_{p\le\min(s,t),\,p\equiv1(q)}(\log p)^2$. Partial summation of the fixed-$q$ prime number theorem gives $\sim u\log u/\varphi(q)$ at $u=\min(s,t)\to\infty$. Restoring odd $k\ge3$ changes the entire signed prefix by $O(Z^{1/3}\log Z)$ uniformly on $[0,2Z]$: each such base is at most $(2Z)^{1/3}$ and its total weight is at most $\log(2Z)$. This error is $o(\sqrt{V_Z})$.

For clarity, the normalized process $(B(Zs)-\mu_d(Zs))/\sqrt{V_Z}$ converges in law on $0\le s\le2$ to standard Brownian motion $W(s)$. One direct proof interpolates the independent first-power jumps linearly in variance time, giving the jump for $p$ the interval length $(\log p)^2/V_Z$. The largest normalized jump vanishes. Characteristic functions of sums over disjoint intervals converge to those of independent Gaussian increments, by expanding $\log\cos u=-u^2/2+O(u^4)$. Partial jumps at fixed endpoints have vanishing size. For tightness, an interpolated increment over variance time length $h$ has squared coefficient sum at most $h$, including fractional endpoint jumps. Its fourth moment is at most $3h^2$ by independence. The tightness criterion for continuous processes applies. The deterministic variance clock at $Zs$ tends uniformly to $s$ on this compact interval by monotonicity, the prime number theorem, and continuity of the limit. The higher-power error above gives the asserted convergence for the original process in the uniform approximation by continuous paths.

Consequently $F_Z/(Z\sqrt{V_Z})$ tends in distribution to $\int_1^2 W(s)_+\,ds$. These normalized areas have bounded second moments by Cauchy–Schwarz on the integral and the variance bounds. Expectations converge, giving the displayed constant from $\mathbb E W(s)_+=\sqrt{s/(2\pi)}$. The zero-cost fraction also has a limit: it tends to $1/4$. For this statement one can take integer $Z$ with $2Z$ composite and no active receipt at $2Z$ (in particular dyadic $Z\ge2$). A positive value at an isolated right endpoint is then absent, so zero cost is equivalent to a nonpositive maximum. For arbitrary endpoints the left-limit and full maxima differ by at most one normalized jump, which tends to zero. The Brownian maximum over $[1,2]$ has the law of $X+|Y|$ for independent standard normals, by the reflection principle; it has a continuous distribution at zero, and $\Pr[X\le-|Y|]=1/4$. Thus the cuts have the long correlations of an integrated walk even when the prime labels themselves are independent.

## Information cost of selecting a subfamily

**PROVED.** Put $b(t)=t/\varphi(q)-B(t)$, $D_0=\int_Z^{2Z}b(t)_+dt$ and $D_d=\int_Z^{2Z}(t/\varphi(q)-\mu_d(t))_+dt$. Symmetry of $S(t)=\sum_p\varepsilon_p w_p(t)$ gives the pointwise identity

$$
\mathbb E(b+S)_+-b_+=\tfrac12\mathbb E(|S|-|b|)_+.
$$

In particular $D_0\le\mathbb E D_d\le D_0+\mathbb EF_Z$. This isolates the unaveraged prime-progression debt $D_0$.

For any law $Q$ on the active signs, let $H= {\rm KL}(Q\Vert U_Z)$ in nats and $A_p=\int_Z^{2Z}w_p(t)\,dt$. Then

$$
\mathbb E_Q D_d\ \le\ D_0+\mathbb E_{U_Z} F_Z+
                \sqrt{2H\sum_p A_p^2},
\qquad \sum_p A_p^2\sim \frac43 Z^2 V_Z .
$$

Flipping one sign changes $D_d$ by at most $2A_p$. The independent-coordinate reveal martingale and Hoeffding's lemma give $\log\mathbb E_U\exp(\lambda(D_d-\mathbb E_U D_d))\le\lambda^2\sum_p A_p^2/2$. Jensen's inequality after the change of measure bounds the left-hand mean excess by $H/\lambda+\lambda\sum_p A_p^2/2$. Minimizing proves the inequality. For the asymptotic, integrate the normalized Gram kernel from the previous section on $[1,2]^2$. Its limit is $\min(s,t)$, with integral $4/3$. Equivalently the first-power calculation weights the squared prime jump by the square of its remaining time on the band. The higher-power contribution is negligible by its uniform bound on the sum of absolute weights. [Duchi, bounded differences in *Statistics and Information Theory*](https://web.stanford.edu/class/stats311/lecture-notes.pdf)

Conditioning the conductor family on an event of probability at least $Z^{-C}$ costs at most $C\log Z$ nats. This preserves the $Z^{3/2+\epsilon}$ scale of the **excess above $D_0$**, uniformly over such choices. The sign at 19 costs zero after projection onto the active coordinates. Conversely for each $Z$ some admissible prime conductors have all active signs $+1$, a positive-density event for that fixed $Z$. They receive no mass through $2Z$, giving $D_d=3Z^2/(2\varphi(q))$ on that band. Those conductors vary with $Z$. Their cost demonstrates why this product law cannot simply be specialized to an arbitrary fixed arithmetic character. The fixed-conductor task requires control of its time correlations plus the common prime clock, or a direct one-sided estimate that cancels them together.
