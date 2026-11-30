# One tournament bit per rational prime for a unitary Hecke character

**PROVED (reduction).** Fix any number field $K$ of degree $d$ and continuous unitary Hecke character $\chi$. An online choice of one of two seven-vertex tournaments at each rational prime retains every obstruction to a holomorphic logarithm of $L_K(s,\chi)$ in $\Re s>1/2$. The prime labels and their order are part of the data. The construction takes the arithmetic coefficients as input. **OPEN.** The required global cancellation for its signs still needs proof.

## Reducing the Euler product

Order the rational primes $p_1<p_2<\cdots$ and put
$$
 a_p=\sum_{\substack{\mathrm N\mathfrak p=p\\\chi\ \mathrm{unramified\ at}\ \mathfrak p}}
                   \chi(\mathfrak p).
$$
The bound $|a_p|\le d$ holds even at primes ramified in the field. On $\Re s>1$, expansion of the Euler factors of the finite-part $L$-function gives
$$
 \log L_K(s,\chi)=\sum_p a_p p^{-s}+E(s).
$$
The remainder $E$ contains the terms $\chi(\mathfrak p)^k p^{-f k s}/k$ with $fk\ge2$, where $f$ is the residue degree. Their sum over primes above a fixed $p$ is bounded in absolute value by $d\,p^{-2\sigma}/(1-p^{-\sigma})$ for $\sigma=\Re s>0$. Thus $E$ is holomorphic on $\Re s>1/2$. The strict boundary matters. For $K=\mathbb Q,\chi=1$ the prime-square terms alone diverge at $s=1/2$.

## Choosing the physical arc

At odd prime *indices* use the real axis, at even indices the imaginary axis. Begin with discrepancy $r_0=0$. Set $u=r_{j-1}+a_{p_j}$. On a real step set $\epsilon_j=\operatorname{sgn}(\Re u)$ and $b_{p_j}=2d\epsilon_j$. On an imaginary step set $\epsilon_j=\operatorname{sgn}(\Im u)$ and $b_{p_j}=2di\epsilon_j$. Take $\operatorname{sgn}(0)=1$ and update $r_j=u-b_{p_j}$. Between two updates the active coordinate accumulates at most $2d$. If its absolute value just after its previous update was at most $2d$, its value before rounding is in $[-4d,4d]$. Rounding to the nearer of $\{-2d,2d\}$ restores the bound. The initial updates satisfy the same estimate. The inactive coordinate has absolute value at most $3d$. Thus $\sum_{j\le J}(a_{p_j}-b_{p_j})=r_J$ is uniformly bounded. On this alternating schedule $2d$ is the smallest amplitude that works for all sequences with $|a_p|\le d$. The constant input $d$ accumulates real mass at every step, and only half of the steps can discharge it.

For the sign use the seven-vertex $25\leftrightarrow27$ single-arc flip with the same seven closing presentations on both sides. Choose height 25 for $-1$ and 27 for $+1$. The decoder is $\epsilon_j=H(T_{p_j})-26$. Each finite prefix is realized as one marked tournament by taking the ordered sum of the cells with every cross-arc forward. No directed cycle crosses cells. Its ordinary Hamilton-path total is the product of the cell heights because every spanning path traverses the blocks in order. Interchanging cell states preserves that product but typically changes the prime-indexed series. The norm labels and marked blocks carry essential information. [Seven-vertex construction and proof](../seven_path_fifteen_choices_20261130/PORTS.md)

**Why the marking has to carry arithmetic input.** Fix any number field and a place of norm \(q>1\). The norm twists \(\mathrm N^{it}\) take every unit complex value \(q^{it}\) at that place. The zeros of \(\det(I-uA)\) for a finite unweighted tournament with adjacency matrix \(A\) are algebraic. Substituting \(u=X/\sqrt q\), or making any fixed nonzero algebraic rescaling, keeps them algebraic. Even allowing all finite tournaments therefore misses uncountably many inverse Euler polynomials \(1-q^{it}X\) at this single place. The Paley construction hits a specific algebraic phase. The prime-indexed sign construction handles the continuously varying input by using an infinite sequence. [Exact Paley factor](GEOMETRY.md)

## Exact analytic scope

Let $B(s)=\sum_p b_p p^{-s}$ initially on $\Re s>1$. Partial summation gives a holomorphic function on $\Re s>0$,
$$
 U(s)=s\int_1^\infty \left(\sum_{p\le x}(a_p-b_p)\right)x^{-s-1}\,dx.
$$
It coincides with $\sum_p(a_p-b_p)p^{-s}$ where the latter converges absolutely. Hence $\log L_K=B+U+E$ on the original domain and the correction $U+E$ is holomorphic on $\Re s>1/2$.

For a norm character $\chi(\mathfrak a)=\mathrm N(\mathfrak a)^{it}$ put $s_0=1+it$ and $P(s)=(s-s_0)/(s+1)$. For all other characters put $P=1$. The standard Hecke continuation makes $P L_K$ holomorphic on $\Re s>1/2$, with a nonzero value at a removed pole. Choose a logarithm of $P$ initially on $\Re s>1$. Then
$$
 \boxed{\quad L_K(s,\chi)\text{ has no zeros in }\Re s>1/2
 \quad\Longleftrightarrow\quad
 B(s)+\log P(s)\text{ extends holomorphically to }\Re s>1/2.\quad}
$$
The forward implication takes a logarithm of the nowhere-zero function $P L_K$ on the simply connected half-plane and subtracts $U+E$. Conversely, exponentiating the putative extension plus $U+E$ gives $P L_K$ by unique continuation. Branches can be matched on the original domain. The functional equation identifies the assertion for all characters with Hecke GRH.

A sufficient target, written entirely in terms of the marked bits, is
$$
 \sum_{p\le x} b_p\log p =
 \begin{cases}
  x^{1+it}/(1+it), &\chi=\mathrm N^{it},\\
  0, &\text{otherwise}
 \end{cases}
 +O_{K,\chi,\eta}(x^{1/2+\eta})\qquad(\text{each }\eta>0).
$$
Indeed the corresponding sums for $a_p$ differ by $O_d(\log x)$ by partial summation. Restoring the terms of residue-degree times repetition at least two costs $O_d(\sqrt{x}\log^2(2x))$. For each $m=fk\ge2$ there are at most $x^{1/m}$ candidate rational primes, and $\sum_{\mathfrak p\mid p} f\le d$. The restored sum is the summatory coefficient of $-L'_K/L_K$. A second partial summation continues that logarithmic derivative to the half-plane with only the prescribed pole of residue one at $1+it$ in the norm-character case. A zero would yield a pole with negative residue. The estimate is the outstanding analytic step.

## A hostile control preserving all finite block frequencies

**PROVED.** For synthetic input $a_p=0$, the algorithm emits the periodic signs $+,+,-,-$. Its $B$ is holomorphic on $\Re s>0$ by bounded partial sums. Fix $1/2<\beta<1$. From the negative real steps in each sufficiently large dyadic interval $[2^m,2^{m+1})$, flip $\lfloor 2^{\beta m}/m\rfloor$ signs. Those steps have index $3\bmod4$, so the prime number theorem supplies enough candidates. The changed indices have density zero among primes. Consequently every fixed finite sign-block frequency is preserved, including the frequencies with index modulo four specified. One edit affects at most the block length many starting positions.

Each flip adds $4d p^{-s}$ to the signed series. The added series converges for real $s>\beta$ and diverges to $+\infty$ as $s\downarrow\beta$, by comparison on each interval with $2^{(\beta-s)m}/m$. The perturbed series cannot extend holomorphically through $\beta$. Both tapes use the same legal seven-vertex cells with the same closing paths inside each cell. This tests the sufficiency of local tournament statistics. The perturbed tape is synthetic and makes no assertion about zeros of an arithmetic $L$-function.

## Every finite prefix can satisfy exact quadratic reciprocity

**PROVED (stronger arithmetic hostile control).** Fix the same $\beta$. At $K=\mathbb Q$ start with raw coefficients $c_{p_j}=(-1)^j$. Their partial sums are bounded. Change $\lfloor2^{\beta m}/m\rfloor$ of the negative coefficients to $+1$ in every sufficiently large dyadic interval. The perturbed coefficient series acquires the positive term $2\sum_{p\ \mathrm{changed}}p^{-s}$, so it has a singularity at $\beta$ by the preceding argument. The rounding correction is holomorphic on $\Re s>0$, so its seven-vertex sign readout also has this singularity. The artificial Euler factors $(1-c_p p^{-s})^{-1}$ have higher-power logarithm holomorphic on $\Re s>1/2$.

Nonetheless **every finite prefix of the same perturbed table**, including its exact seven-vertex readout, agrees with a primitive quadratic Dirichlet character of prime conductor. To see this, fix primes through $p_J$. Choose the residue of $q$ modulo 8 to be 1 or 5 to give the prescribed symbol $(2/q)$, in either case with $q\equiv1\bmod4$. For each odd $p\le p_J$ choose a nonzero residue $u_p\bmod p$ with $(u_p/p)=c_p$. The Chinese remainder theorem gives a reduced progression combining these congruences. Dirichlet's theorem supplies a prime $q>p_J$ in it. By quadratic reciprocity, $(p/q)=(q/p)=c_p$. The primitive character $(\cdot/q)$ therefore gives exactly the desired initial coefficients, and the deterministic rounding makes the same arc decisions. The quantifiers are $\forall J\,\exists q_J$. A test demanding one compatible global character, or an estimate uniform in growing conductor, retains information this prefix test loses. This obstruction already appears among residue-symbol patterns, before infinite-order archimedean characters enter.

## Prior work and the numerical frontier

For $K=\mathbb Q(i)$, $\chi((\alpha))=(\alpha/|\alpha|)^4$ is well defined because fourth powers kill the units. At $(2+i),(2-i)$ the phases are $(-7+24i)/25$ and its conjugate. Their quotient is a non-torsion element of $\mathbb Q(i)$. If the squared phase were torsion, the phase itself would be torsion, whereas it differs from each of the four Gaussian roots of unity. For a finite-order character times a common norm twist the quotient on two ideals of equal norm is a root of unity. This recovers the hostile angular example. The degree-one coefficient is $-14/25$. The online code permits bounded cumulative error while retaining the half-plane obstruction. The earlier packet's Galois transfer, fixed-prime twists and late-window criterion give complementary analytic tools. [Earlier Gaussian and general-field packet](../hecke_grh_dyadic_twist_packet_20261130/README.md)

There is a literal Gauss-disk version of the encoded input in this field. For the character \(\chi_m((z))=(z/|z|)^{4m}\), \(m\) a positive integer, each ideal of norm \(p\) has four Gaussian generators. The fourth-power convention cancels the four units. Therefore
\[
a_p=\frac{1}{4p^{2m}}\sum_{u^2+v^2=p}(u+iv)^{4m}
\]
at *every* rational prime, including 2, and the sum is empty at inert primes. For \(m=1,2\) its values at 5 are \(-14/25,-1054/625\), respectively. The sufficient square-root estimate above is thus exactly an estimate for these angular weights on **prime-norm shells** inside the disk of radius \(\sqrt x\), with the factor \(\log p\) on each shell. This makes explicit the additional prime restriction compared with the angular theta sums over all shells or the count based on the gcd of a lattice point. [Gaussian eighth harmonic and the \(E_8\) comparison](../gaussian_eighth_harmonic_e8_trace_clock_20261130/README.md) · [Gcd-selected tournament disk](DISK.md)

Axiom's Ramanujan–Petersson report gives local Hecke-eigenvalue bounds for holomorphic cusp eigenforms. The bounded-discrepancy argument above already starts with a local coefficient bound. The hostile control identifies the missing cancellation between primes. The linked rank-32 paper applies totally real Dedekind-zeta ERH to a class-group certificate and a Selmer bound for one elliptic curve. Long Mathematics records an open residual-decay problem for its dihedral transfer. The present reduction shifts the missing estimate to a norm-weighted sign sum for each character. [Ramanujan–Petersson report](https://github.com/AxiomMath/RamanujanPetersson/blob/main/TechnicalReport.pdf) · [Rank-32 paper](https://github.com/AxiomMath/erh-preprint/blob/main/rank32/rank32_paper.pdf) · [Dihedral transfer status](https://github.com/long-mathematics/grand-riemann-hypothesis)

**CITED (reported theorems).** Hu's Theorem 1.2 reports $\Re s>7/8$ for arbitrary fields and continuous unitary Hecke characters. Liu's 20 November 2026 preprint reports the stronger $\Re s>\theta_G$, $\theta_G\approx0.873332637445905$, in Theorem 7.33. Liu reports formalization in progress. Both bounds leave a gap to $1/2$. The encoding and its cancellation target use neither numerical zero-free bound. [Hu](https://hexagonmath.org/2610.00216v2) · [Liu](https://hexagonmath.org/2611.00741v1) · [Long Mathematics scope and source status](https://github.com/long-mathematics/grand-riemann-hypothesis/blob/main/SOURCE_STATUS.md)

**FINITE-EXACT controls.** Run the sibling script check_hecke.py with Python 3. It exhausts reachable rounding states on a radius-five Gaussian-integer input disk for twelve steps, checks the bound on both inactive coordinates, checks the periodic zero control and sums the two norm-five phases exactly. It also checks all 128 possible residue-symbol patterns at the primes through 17, using both directions of quadratic reciprocity. Every pattern occurs by prime conductor 33049 among primes greater than 17 congruent to 1 modulo 4.
