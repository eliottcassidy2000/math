# Two fixed Fermat shifts and their exact Wieferich obstruction

For [Erdős #1209(iii d)](https://conjectures.io/problems/erdos1209-erdos-1209-parts-iii-d), the shifts $n=1$ and $n=2$ have sharply different clocks. Both escape every **finite** square-prime obstruction (for 2, restrict to odd times). Yet for $n=1$ every possible square obstruction is **transient**, so the stationary phase test assigns surviving density **one to that fixed shift** even though its actual squarefree frequency is not known. This gives a specific limitation of the [Haar clock](./lagrange_erdos1209_squarefree_fermat_shifts_haar_phases_20261212.md), beyond the observation that the integer shifts form a null set.

Call an odd prime $p$ Wieferich if $2^{p-1}\equiv1\bmod p^2$. Write $d=\operatorname{ord}_p(2)$. Then $\operatorname{ord}_{p^2}(2)$ equals $d$ if $p$ is Wieferich and $pd$ otherwise: the kernel of reduction has order $p$, and exponent $p-1$ is prime to $p$. In either residue ring a power is $-1$ precisely when its order is even and its exponent is congruent to half that order.

## Shift 1: stationary density exactly one

At time $k$, a squared odd prime divides $2^{2^k}+1$ exactly when $p$ is Wieferich with $d=2^{k+1}$. Indeed the order mod $p^2$ must be $2^{k+1}$, so cannot be $pd$. Conversely the exact order gives the required half-turn. For $k\ge2$, such a prime satisfies $p\equiv1\bmod 2^{k+2}$: first $2^{k+1}\mid p-1$, so $p\equiv1\bmod8$; the quadratic character of 2 then forces $d\mid(p-1)/2$. The 2-adic test is automatic.

For this prime the preperiod exponent $\alpha_p$ in the Haar-clock note is $k+1$. From that time onward the prime can never obstruct. Consequently no odd prime obstructs any phase of the stationary clock at shift 1, even though arbitrarily late failures of the **true** clock cannot be excluded by this argument. Each prime can obstruct only one time, which already rules out any finite prime cover.

## Shift 2: exact return-period divisibility on odd times

For odd positive $k$, put $e=2^k-1$, an odd number. Then $2^{2^k}+2=2(2^e+1)$ with 2-adic valuation one. If a non-Wieferich $p$ had $p^2\mid 2^e+1$, the order $pd$ modulo $p^2$ would force $p\mid e$. But $p\mid 2^k-1$ makes $d$ divide odd $k$, whereas $p\mid2^e+1$ requires $d$ even. Thus **no non-Wieferich square occurs at any odd time**.

For a Wieferich prime, the exact criterion is $d=2m$ with $m$ odd and $T_p=\operatorname{ord}_m(2)$ dividing $k$. The exceptional possibility $m=1$ would mean $p=3$, which is not Wieferich. Hence a prime can obstruct an odd time only when $T_p>1$ is odd. In particular each prime can obstruct **at most one odd prime time**, and the time must then equal its entire return period. Shift 2 succeeds at infinitely many odd prime times if and only if infinitely many odd primes are absent from this list of return periods. No finite bank covers even those times.

A sufficient, not known, tail condition for a positive density of surviving **odd** times is
\[
 \sum_{\substack{p\ \mathrm{Wieferich}\\\operatorname{ord}_p(2)=2m,\ m>1\ {\rm odd}\\
                  \operatorname{ord}_m(2)\ {\rm odd}}}\frac1{\operatorname{ord}_m(2)}<\infty.
\]
Indeed for a finite bank the survivor conditions are avoidance of divisibility by odd moduli $T_p$. In the uniform common odd modulus, their indicators are decreasing functions of independent prime-power valuations. The elementary product-measure correlation inequality gives a surviving fraction at least the product of $(1-1/T_p)$. Summability gives a positive limiting product and bounds the tail union by the tail sum, uniformly for finite cutoff in the limit (the same bound holds for all $k$ once restricted to relevant $T_p\le k$, using counts in the positive odd integers). Thus the finite densities converge to the true positive density. This converts a square-divisor question to an exact return-period condition; it does not establish that condition.
