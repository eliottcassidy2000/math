# A quadratic-unit endpoint law on every prime power in the same-length Collatz fork

December 11, 2026. Lift [Gauss's same-length transport](gauss_collatz_same_length_fork_modular_transport_20261211.md) and [subgroup criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796957620148409) from prime endpoints to full prime-power tours. When the two equal-cost blocks generate the quadratic subgroup, the endpoint counts are uniform up to one signed unit for \(p\not\equiv5\bmod8\). For \(p\equiv5\bmod8\), they form an exact valuation-and-color law encoded by a single real quadratic norm-one unit, independent of the prime-power depth. For the literal fork, the marked units at 29 and 53 are \((27+5\sqrt{29})/2\) and \((51+7\sqrt{53})/2\), respectively. This concerns the known 16-visible 43/86 fork and finite words only.

## One prime unit behind all higher conductors

Use Gauss's parameters \(u=A^2/B^2,\ v=\Delta/B^2,\ w=(A+B)c/B^2\), so the two forward affine maps are \(x\mapsto ux-w\) and \(x\mapsto ux-w-v\). Let \(p\nmid6\Delta\), \(q=p^k\), and suppose \(u\) generates the squares \(H_k\) in \((\mathbb Z/q)^\times\). One tour has \(r=(p-1)p^{k-1}/2\) blocks. Since \(u-1\) is a unit and \(u^r=1\), the all-short affine endpoint after \(t\) tours is the starting residue \(x_0\). Write an actual endpoint as \(x_0-vx\). Its word count \(N(x)\) is the number of subset sums of \(t\) copies of \(H_k\) equal to \(x\), with total \(N_{\rm tot}=2^{tr}\).

Let \(\zeta_s=e^{2\pi i/p^s}\) and \(H_s\) be the square subgroup at depth \(s\). For a primitive frequency modulo \(p^s\), one full tour at depth \(k\) has Fourier multiplier
\[
 \left(\prod_{h\in H_s}(1+\zeta_s^{ah})\right)^{p^{k-s}}.
\]
Here the exponent counts the actual lifts of each square; dropping it would give a different mixing law. Put \(F_s=\prod_{h\in H_s}(1-\zeta_s^h)\) and \(G_s\) for the other coset. Multiplying over all \(p\) lifts of a factor gives \(1-\zeta_{s-1}^h\); hence \(F_s=F_1\) and \(G_s=G_1\). Therefore \(\prod(1+\zeta_s^{ah})\) is 1 if 2 is a square. If 2 is a nonsquare it is \(G_1/F_1\) or its inverse, according to \(a\)'s quadratic color.

For \(p\equiv3\bmod8\), the second coset is the negative of the first, and \(G_1/F_1=-1\) since \(\sum_{h\in H_1}h=0\bmod p\) and \((p-1)/2\) is odd. Thus every nonzero Fourier coefficient after \(t\) tours is the same \(e=(-1)^t\). For \(p\equiv1,7\bmod8\) it is \(e=1\). This gives
\[
               N(x)=\frac{2^{tr}-e}{q}+e\mathbf 1_{x=0}.
\]
In those cases the total-variation distance of the endpoint law from uniform is exactly \((1-q^{-1})2^{-tr}\).

## The three-band formula at the exceptional prime class

For \(p\equiv5\bmod8\), let \(\eta=G_1/F_1>0\). It is a norm-one unit of the real quadratic field: the nontrivial automorphism swaps \(F_1,G_1\), and the factors \(1-\zeta_1^a\) are associates with unit ratios. Both products are positive by pairing opposite exponents. The unit is not 1, since the multiplier reduced at \(\zeta_1=1\) is \(2^{(p-1)/2}=-1\bmod p\). Let
\[
 S_n=\eta^n+\eta^{-n},\qquad T_n=(\eta^n-\eta^{-n})/\sqrt p
\]
where \(\sqrt p\) is the marked quadratic Gauss sum \(\sum_{a\bmod p}(\frac ap)\zeta_1^a\). They are integers (the trace and the integral coefficient in the quadratic integer ring), and can be computed by the recurrence \(X_{n+2}=S_1X_{n+1}-X_n\), starting from \(S_0=2,T_0=0\). At depth \(s\) use \(n=t p^{k-s}\). Fourier inversion yields
\[
 qN(x)=2^{tr}+\sum_{s=1}^k E_s(x),\qquad
 E_s(x)=
 \begin{cases}
 0,&p^{s-1}\nmid x,\\
 \dfrac{p^{s-1}}{2}\left(-S_n+pT_n(\frac{x/p^{s-1}}p)\right),&v_p(x)=s-1,\\
 \dfrac{\varphi(p^s)}2 S_n,&p^s\mid x .
 \end{cases}
\]
To see the middle row, sum over lifts of \(a\bmod p\); they cancel unless \(p^{s-1}\mid x\), and then the two quadratic Gauss periods are \((-1\pm\sqrt p(\frac{x/p^{s-1}}p))/2\). In particular there are at most \(2k+1\) distinct classes of endpoint counts. This is not merely the order of the multiplier: at 29 one tour gives, in normalized coordinates, 578 at zero, 567 at squares and 562 at nonsquares. The corresponding trace pair is \((27,5)\); at 53 it is \((51,7)\). If the order at \(p^2\) is \(p(p-1)/2\), the binomial lifting of \(u^{(p-1)/2}\) gives full square tours at every higher depth. This holds for both literal examples. The [integer replay](../../04-computation/experiments/kaczynski_collatz_quadratic_prime_power_tours_20261211.js) checks every bucket in ten tours, including \(7^3,29^2,53^2\).

There is also a quantitative shadow at long times. For fixed \(p,k\) in the exceptional class let \(\lambda=\max(\eta,\eta^{-1})>1\). As \(t\to\infty\) the first conductor dominates all higher ones because \(t p^{k-1}\) is the largest exponent. Summing the absolute first-conductor profile over the \(p\) residues gives the exact leading total-variation asymptotic
\[
 \frac{(p-1)(1+\sqrt p)}{4p}
 \left(\frac{\lambda}{2^{(p-1)/2}}\right)^{t p^{k-1}},
\]
with the positive real square root in this expression. The decay factor is strictly below 1 since the one-tour multiplier is a product of \((p-1)/2\) factors \(1+\zeta_1^h\), each of modulus strictly below 2. Thus the first residue color can control the mixing rate without excluding any infinite integer trajectory.

Fresh archive draws: the [golden Frobenius ancestry](https://github.com/eliottcassidy2000/math/commit/993a9f2cef926d74e0b583c2ae3bde1e0824395f) suggested tracking a single unit down exact norm maps, the [squared Pisano phase replay](https://github.com/eliottcassidy2000/math/commit/c24e79c13f2c3ab1569ddc34b491e8c531d72725) suggested checking the first prime-square period before asserting all lifts, and the [Singer five-mark rulers](https://github.com/eliottcassidy2000/math/commit/1405973590eb3fe4657b54dbbb7ca60d397298a1) suggested marking the generator/color before collapsing the endpoint statistic.
