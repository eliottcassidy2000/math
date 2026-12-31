# A two-label integer test for one exceptional peak

**PROVED reduction.** A single large value of a disk band forces a positive bias in comparisons between just **two signs**. One can require the product of the two spectral labels to be squarefree, prime to 10, and supported on split primes. The signs use only integer square roots. The inequality below is equivalent to Hardy's conjecture. Proving the inequality is **OPEN**.

## The finite table

Let $C$ be [Cassidy's constant](../../../research/torus-cassidy-constant.md), $\delta=1-\rho$ the Jacobi deficit. It suffices to use positive integers $j$ passing
$$
                        1-\cos(2\pi j/C)\le\delta.                 \tag{1}
$$
One may also impose the [second return condition](../../../research/torus-hardy-grid.md#addition-in-the-sampling-coordinate) or simply use all $j$. Only bounded gaps are used. The integer $j$ will approximate a twelfth root involving **both** radius and band, not the original radius index.

For each such $j$ form the finite set of integer rows and their real cutoffs
$$
 \lceil j^7/16\rceil\le h\le 2j^{11},\qquad X=j^{11}/h,\qquad
                       j^{12}<jhm\le2j^{12}.
$$
Equivalently $X<m\le2X$. Define
$$
 b(k)=
 \begin{cases}+1 & \lfloor\sqrt{16k}\rfloor\bmod4\in\{0,3\},\\
              -1 & \lfloor\sqrt{16k}\rfloor\bmod4\in\{1,2\}.
 \end{cases}
$$
On positive integers this is exactly $\operatorname{sgn}\cos(2\pi\sqrt k)$. A boundary would require $16k$ to be an odd square.

Use ordered pairs $m,n$ of labels in the same interval and put
$$
 E(j,h)=\sum_{\substack{X<m,n\le2X\\mn\ {\rm squarefree}\\
                 p\mid mn\Rightarrow p>5,\ p\equiv1\bmod4}}
       2^{\omega(mn)} b(jhm)b(jhn),\qquad
                 Q(j,h)=X^{-3/2} E(j,h).
$$
Here $p$ ranges over primes, and $\omega$ counts distinct prime divisors. The integers count agreements minus disagreements, with a choice between the two conjugate Gaussian primes at every prime in the product. A pair $m=n$ is possible only for $m=n=1$. The one-sided test is
$$
 \boxed{\quad E(j,h)\le C_\epsilon j^\epsilon X^{3/2}
            \quad\text{for every }\epsilon>0\text{ and all tested rows}.\quad} \tag{2}
$$
No unbounded sequence of moments, arbitrary phase offsets or moving prime threshold occurs in (2).

## What a peak forces

Use $S_M(t)=\sum_m \phi(m/M)r_2(m)m^{-3/4}e(t\sqrt m)$ with $e(x)=\exp(2\pi i x)$ as in [the disk band formula](../cassidy_concentration_20261229/MIXED.md). Suppose $1\le M\le t$, $t$ large and $V=|S_M(t)|\ge t^\kappa$ for some fixed $\kappa>0$. For at least one $Y\in\{M/2,M\}$ the following holds. Put $J=(t^2Y)^{1/12}$. For **every** integer
$$
                |j-J|\le JY^{-1/4} V^{1/2}                         \tag{3}
$$
there is a row with $Q(j,h)\gg V^2$. Constants can depend on the smooth cutoff and $\kappa$. In particular $\gg V^{1/2}(t/Y)^{1/6}$ different accepted tables see the peak. At $t=M^{41/40}$ this gives at least a constant times $V^{1/2}M^{1/240}$ tables. These witnesses can be correlated. Their multiplicity does not justify an independence assumption.

The [pointwise budget](../cassidy_concentration_20261229/MIXED.md#proof-at-all-orders-and-both-ends) $\sup_{1\le M\le t}|S_M(t)|\ll_\epsilon t^\epsilon$ for dyadic bands implies Hardy's $P(x)\ll_\epsilon x^{1/4+\epsilon}$ by dyadic summation with the disk phase and a smooth cutoff at scale $t$. Thus (3) proves the difficult implication from (2) to Hardy. If $t$ is between powers of two take the last band at the preceding power of two, comparable to $t$. The normalized truncation remainder is still subpower.

## The prime calculation at fixed $j$

Let $g(m)=r_2(m)/4$, and $f(m)=2^{\omega(m)}$ for squarefree $m$ supported on primes $p\equiv1\bmod4$ above 5, zero otherwise. Include $f(1)=g(1)=1$. For an arithmetic function $a$ put
$$
 T_a(h)=X^{-3/4}\sum_{X<m\le2X} a(m)b(jhm).
$$
Set it to zero for $h>2j^{11}$. The key equality for Dirichlet convolution is exact on these rows:
$$
                   T_{a*c}(h)=\sum_{d\ge1} c(d)d^{-3/4}T_a(dh).
                                                                    \tag{4}
$$
Indeed $m=dm'$ changes $X$ to $X/d$ and transfers the factor $d$ to $h$ without changing $jhm$. Each table is closed toward its finite upper end. There is no loss for comparing a peak at one scale with the supremum over arbitrarily large radii.

The [Gaussian prime factors](../../../research/torus-hardy-coprime.md#removing-powers-and-shared-primes) give $f=g*c$, $g=f*e$, where $c$ has factors $1-3z^2+2z^3$ on retained split primes, $(1-z)^2$ at 5, $1-z^2$ on inert primes and $1-z$ at 2. The local factors of $e$ are their reciprocals. Both absolute series converge at $3/4$, by cancellation of the linear terms at the infinite set of primes and $2p^{-3/4}<1$ on retained split primes. Therefore
$$
       \max_h |T_g(h)|\asymp \max_h |T_f(h)|=:A_j.                  \tag{5}
$$
All constants are independent of $j$. The same argument works on the multiples of any single row index.

For squarefree $D$ let $f[D](m)=f(m)[D\mid m]$. At $p\mid D$ its multiplier relative to $f$ is $2z/(1+2z)$, or the sequence is zero. Thus by (4),
$$
     |T_{f[D]}(h)|\le A_j\prod_{p\mid D}\frac2{p^{3/4}-2}.
$$
Möbius inversion for $(m,n)=1$ now yields
$$
 Q(j,h)=\sum_D\mu(D) T_{f[D]}(h)^2,\qquad
 |Q(j,h)-T_f(h)^2|\le \eta A_j^2,\quad
 \eta=\prod_{p>5,\ p\equiv1(4)}
 \left(1+\frac4{(p^{3/4}-2)^2}\right)-1<0.59 .
$$
In particular
$$
 \boxed{\quad 0.41 A_j^2\le\max_h Q(j,h)
          \le\max_h|Q(j,h)|\le1.59 A_j^2 .\quad}                   \tag{6}
$$
The lower bound uses a maximizing row, not an arbitrary one. The absolute factor for 5 alone is greater than one. This explains its removal here, without asserting that all other proofs must remove it.

**FINITE-EXACT.** The [checker](binary.py) rounds fourth roots down for retained primes below 4096. For the tail majorize primes by $4i+1$, $i\ge1024$. The sum of the extra factors above 1 is at most $2(1-2/512)^{-2}/\sqrt{4093}$ by comparison with the integral from 1023. For any upper bound $u<1$ on that sum the remaining product is at most $1/(1-u)$. The checker also compares the integer rows with the two Euler expansions and the pair estimate in both entire tables $j=1,2$. Run `python3 -B binary.py | diff -u binary.out -` for the [output](binary.out).

## Isolating the first harmonic

For a real interval parameter $Y$ put
$$
 U_Y(s)=Y^{-3/4}\sum_{Y<m\le2Y}g(m)\operatorname{sgn}\cos(2\pi s\sqrt m).
$$
For the two choices $Y=M/2,M$ let $Z_Y$ denote the portion of $S_M$ on $(Y,2Y]$. The cutoff vanishes at the two exterior endpoints. Choose a fixed smooth multiplier supported inside $(1/2,2)$ and equal to
$$
                2\pi\, \phi((Y/M)u^2)\,u^{-3/2}
                  \qquad(1\le u\le\sqrt2).
$$
Let $K$ be its inverse Fourier transform, with the forward transform using $e(-su)$. Then
$$
           Z_Y(t)=\int_{\mathbb R} K(v) U_Y(t-v/\sqrt Y)\,dv.       \tag{7}
$$
Indeed the coefficient of the positive first harmonic of the sign function is $2/\pi$. The multiplier selects it, since the other positive harmonics start at 3 and the whole first band ends at $\sqrt2$. This identity follows also by taking Fejér means before convolution. They are bounded by one and converge except on a set of measure zero. The multiplier restores $r_2=4g$ and the power of $m$. Two fixed smooth extensions suffice. Choose $Y$ with $|Z_Y(t)|\ge V/2$. In particular $V\ll Y^{1/4}$, so (3) has relative width $o(1)$ and $Y$ grows at least as a fixed power of $t$.

For a prescribed $j$ in (3), sample $s=t-v/\sqrt Y$ by the nearest $\sqrt{jh}$ in the variable $s^2$, choosing $h$ a nearest integer to $s^2/j$. Restrict first to $|s-t|\le1$, losing $O_A(Y^{-A})$ in (7) by rapid decay. All sample rows are admissible for large $t$, since $t^2/J^8=(t/Y)^{2/3}\ge1$, $t^2/J^{12}=1/Y$, and $j/J\to1$. On this interval the mesh in $v$ is $O(j\sqrt Y/t)$. The sign at a sampled argument agrees with the integrand's sign for each $m$ unless $v$ is within a constant times the mesh of a jump for that $m$. In $v$ the jumps are spaced between $1/(2\sqrt2)$ and $1/2$. Their neighborhoods therefore have total $|K|$-integral $O(j\sqrt Y/t)$, uniformly in $m$, using rapid decay. Replacing the signs in (7) costs at most
$$
        O(Y^{1/4}j\sqrt Y/t)=O((Y/t)^{5/6})=O(1).
$$
This is an integrated comparison. Pointwise continuity of the sign function is not required.

At the sampled row, $X=j^{11}/h$ satisfies
$$
              |X/Y-1|\ll Y^{-1/4}V^{1/2}+1/t+j/t^2 .
$$
Replace the interval of labels by $(X,2X]$ and change the normalization accordingly. The divisor bound and the count of changed endpoint integers give error $O_\epsilon(t^\epsilon(1+V^{1/2}))$. This is $o(V)$ for $\epsilon<\kappa/2$. Thus $\max_h|T_g(h)|\gg V$ for this very $j$. Equations (5) and (6) prove (3). Bounded gaps in (1) follow from compactness of the rotation orbit closure as in the grid proof. A finite number of simultaneous returns to neighborhoods of zero also have bounded gaps by the same argument.

## Necessity of the integer test

Assume Hardy. For $t=\sqrt{jh}$, $1/2\le X\le16j^4$ we have $t\ge X/64$. For every integer $k\ge1$,
$$
 X^{-3/4}\left|\sum_{X<m\le2X}g(m)e(kt\sqrt m)\right|
                  \ll_\epsilon (2kt)^\epsilon .                    \tag{8}
$$
This follows from the [smooth disk convolution](../cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs) and the passage to a sharp interval explained in [the moment estimate](MOMENT.md). That passage uses a logarithmic kernel norm and works for any comparable fixed endpoint constants. Small bounded bands are immediate.

For clarity, upper and lower smooth approximants to a half-circle indicator are obtained by enlarging and shrinking its arc by $1/K_0$ at both ends, then convolving with a nonnegative smooth probability bump of radius $1/K_0$. With $K_0\ge8$, each signed approximant has constant coefficient $O(1/K_0)$ and other coefficients $O_A(k^{-1}(1+k/K_0)^{-A})$ in absolute value. Use the positivity of $g$, (8) and $K_0=8+\lceil X^{1/4}\rceil$. The constant term costs $O(1)$ by the elementary disk area estimate. The other terms give $T_g(h)\ll_\epsilon j^\epsilon$ after reducing epsilon, since $t\ll j^6$ and $K_0\ll j$. Equations (5) and (6) prove (2).

**Limit.** A table peak has been converted to an integer agreement bias. No independence of the bits attached to different products is available. Counting the signs in absolute value could still cost $X^{1/2}$ in $Q$, and would not prove (2).
