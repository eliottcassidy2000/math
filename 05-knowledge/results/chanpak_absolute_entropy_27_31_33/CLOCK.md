# Recovering prime-square clock covers from parent counts

**PROVED.** In a cover of the primitive $p^2$ clock by $p+1$ unit speeds at strict threshold $1/(2p)$, the multiplicities of the signed residues modulo $p$ determine the histogram of the speeds' Fermat quotients, up to a common translation. If one Fermat quotient occurs only once among $1,\ldots,(p-1)/2$, those same counts determine the **entire** cover up to that translation. This is an at-most-one theorem for a prescribed count vector. It does not assert that any given vector is realizable.

**FINITE-EXACT.** The singleton condition holds for every prime $5\le p\le997$. For every prime $17\le p\le997$, a cover must have a parent with at most one child. For every prime $17\le p\le113$, it must have an empty parent or at least two singleton parents. The prior unrestricted square-clock exclusion runs through $p=71$. These new exclusions at larger primes concern the stated parent occupations. [Earlier square-clock results](../prime_clocks_plane_tournaments_20261201/SQUARE.md)

## One field element locates the excess in each time parent

Let $G=\mathbb F_p^\times/\{\pm1\}$, $p\ge5$, and $m=(p-1)/2$. For $g\in G$ let $[g]$ be its representative in $\{1,\ldots,m\}$ and put $q_g=Q([g])$, where
$$Q(u)=(u^{p-1}-1)/p\pmod p.$$
This depends only on a signed residue modulo $p^2$. Multiplication adds digits, and $Q(1+pt)=-t$ bijects the kernel over the identity with $\mathbb F_p$. Each speed with parent $g$ and digit $s$ hits precisely the time digit $q_{gy}-s$ over time parent $y$. Indeed at a bad time its product with the speed must equal $\pm[gy]\bmod p^2$, by the strict threshold. This digit representation is inherited from the [five-parent Fourier calculation](../prime_clocks_plane_tournaments_20261201/FIVE-GRAM.md).

Let $d_g$ count speeds in parent $g$. In a cover the $p+1$ tokens over $y$ include every field element once and exactly one extra, $e_y$. The sum of the field elements vanishes. Multiplying all speeds by a unit of trivial parent translates every speed digit by a common constant. Since $p+1\equiv1\pmod p$, one such translation makes the sum of all speed digits zero, uniquely. We now have
$$ e_y=\sum_{g\in G}d_gq_{gy}\pmod p.$$

Define integer histograms $F(z)=\#\{g:q_g=z\}$, $D(z)=\#\{y:e_y=z\}$ and $X(z)=\#\{\text{speeds with }-Q(\text{speed})=z\}$. Summing the time rows at each digit and using that $gG=G$ gives the cyclic convolution identity
$$F*X=m\mathbf1+D\qquad \text{on }\mathbb F_p.$$
The discrete Fourier coefficients of $F$ are all nonzero. The zero frequency is $m$. At a nonzero frequency, a vanishing coefficient would make the integer polynomial $\sum_{z=0}^{p-1}F(z)t^z$ a multiple of $1+t+\cdots+t^{p-1}$. The coefficients cannot all coincide since their sum is $m<p$. This proves uniqueness of $X$.

## When the individual parents can be reconstructed

For each parent $g$ write $X_g(z)$ for its individual histogram at negative digit $z$. At each $y$ the unsummed equations are
$$\sum_g X_g(z-q_{gy})=1+\mathbf1_{z=e_y}.$$
Fix a nontrivial additive character $z\mapsto\zeta_p^{tz}$. Fourier transformation in $z$ gives an $m\times m$ linear system on the transformed $X_g$, with entries $\zeta_p^{tq_{gy}}$. Inverting the column index changes it into a convolution on $G$. Its multipliers, up to replacing a character by its inverse, are
$$\sum_g\chi(g)\zeta_p^{tq_g}.$$
For a multiplicative character $\chi$ of $G$, collect the terms at each digit into a polynomial over $\mathbb Q(\zeta_m)$ of degree at most $p-1$. At least one coefficient is zero since $m<p$. If $F$ has a singleton bin, another coefficient is a single nonzero character value. The polynomial cannot vanish at $\zeta_p^t$, whose minimal polynomial over $\mathbb Q(\zeta_m)$ still has degree $p-1$ since $\gcd(p,m)=1$ and $[\mathbb Q(\zeta_{mp}):\mathbb Q]=\varphi(m)(p-1)$. Thus all these systems are invertible. The missing zero-frequency datum is precisely $\sum_zX_g(z)=d_g$. Inverting the transforms recovers the complete set of digit histograms for every parent from the duplicate locations and the counts. The unknown common translation was already fixed by the normalization.

## A finite integer obstruction without child search

Work in $(\mathbb Z/p^2)[t]/(t^p-1)$, identifying the coefficient vector of a polynomial with its histogram. Modulo $p$, the Frobenius identity gives $F(t)^p=F(1)=m$. Raising to the $p$th power yields $F(t)^{p^2}=m^p\pmod{p^2}$. Hence $F^{-1}=m^{-p}F^{p^2-1}$ exists in this ring. Compute the least nonnegative residues of $X=\mathbf1+F^{-1}D$. A coefficient above $p+1$ rules out the parent multiplicities. Conversely if every coefficient is at most $p+1$, their integer sum is $p+1$: it is congruent to $p+1\bmod p^2$ and at most $p(p+1)<p^2+p+1$. Then every coefficient of $F*X$ is at most $m(p+1)<p^2$. The congruence therefore lifts to the exact nonnegative histogram identity. Passing this test certifies this one marginal only.

Define the deficit $b=\sum_g(2-d_g)_+$. Since $\sum_gd_g=p+1=2m+2$, the total increment above two is $b+2$. At $b=0$ the counts are two in every parent, with two extra increments at parents $a,b'$ that may coincide. Normalize one of them to the identity by common parent multiplication. Then up to an additive constant the known extra digits are $q_y+q_{b'y}$. At deficit one there is a single normalized parent of size one and three extra increments at other parents $i,j,k$, allowing repetitions. The extra digits are $q_{iy}+q_{jy}+q_{ky}-q_y$, up to an additive constant. Such a constant only translates the test histogram.

| Deficit | Primes tested | Normalized presentations | Passing |
|---:|---|---:|---:|
| 0 | All 162 primes from 17 to 997 | 37,962 | 0 |
| 1 | All 24 primes from 17 to 113 | 216,874 | 0 |

The small cases distinguish necessity from sufficiency. At $p=5$, the verified cover $\{1,3,4,6,7,8\}\bmod25$ has parent counts $(3,3)$. At $p=13$, six deficit-zero and twenty deficit-one presentations pass the histogram test, although the prior full square-clock search excludes exceptional covers. At $p=11$ the two filters already exclude both distributions.

From the repository root run the following standard-library replay. It checks every modular inverse by multiplication, verifies the singleton-fiber condition at every prime in range, and enumerates only parent multiplicities.

```sh
python3 -B 05-knowledge/results/chanpak_absolute_entropy_27_31_33/clock_check.py
```
