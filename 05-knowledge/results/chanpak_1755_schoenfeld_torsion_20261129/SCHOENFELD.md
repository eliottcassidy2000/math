# Two modular curves distinguish Chan–Pak atom families

The ordinal-join reduction leaves two infinite arithmetic families to realize, the primes and seven times the primes. Two modular curves of level 11 distinguish these families from their Fourier coefficients in 35 of the 40 reduced classes modulo 55. The remaining five classes have genuine collisions. Schoenfeld's bound counts the arithmetic targets in all classes combined. Realization by a tournament and realization by adjacent tournaments require separate constructions.

## Two scales in the candidate count — PROVED from the atom classification

Let $M$ be the multiplicative monoid of positive odd integers other than 7 and 21. Its atoms are the odd primes other than 7, the values $7p$ for primes $p\ge5$ other than 7, and the three values 49, 63, 343. Ordered joins multiply Hamiltonian path counts, and the three exceptional atoms have known witnesses. Every least further failure of Chan–Pak would therefore belong to one of the two infinite families. [November 17 atom reduction and witnesses](../atomic_symmetry_descent_20261117/ATOMS.md)

For real $x\ge343$ the number of all atoms up to $x$ is

$$
 A(x)=\pi(x)+\pi(x/7)-2 .
$$

The first family removes 2 and 7 from the first prime count. The second removes 2, 3 and 7 from the scaled prime count, then the exceptional family contributes three. Set $B(x)=\sqrt{x}\log x/(8\pi)$ and $\operatorname{li}(x)=\operatorname{Ei}(\log x)$. Under the Riemann hypothesis, for $x\ge18{,}599$ both arguments meet Schoenfeld's threshold of 2,657, giving

$$
 |A(x)-\operatorname{li}(x)-\operatorname{li}(x/7)+2| < B(x)+B(x/7).
$$

At $x=E_{61}=2^{60}(2^{61}-1)$ the central estimate is approximately $3.67780345861691\cdot10^{34}$ and the radius is approximately $7.44991094896810\cdot10^{18}$. These count all arithmetic obligations before subtracting physical witnesses. Which witnesses can share an arc flip remains open.

**CITED.** Schoenfeld proves the prime-counting inequality under RH, Corollary 1, (6.18), p. 339. In his proof the coefficient $(2\pi)^{-1}$ multiplies a squared logarithm at scale $\sqrt{x}$, giving $(8\pi)^{-1}$ in (6.9). Partial summation transfers this coefficient to $\pi(x)$. The finite threshold uses additional numerical estimates. The November 27 verification report covers RH and Dirichlet GRH and reports a formal check of the Chebyshev estimate for $\psi(x)$ at 73.2. The transfer here uses the published prime-counting corollary. [Schoenfeld's paper](https://doi.org/10.1090/S0025-5718-1976-0457374-X) · [Verification report](https://math.mit.edu/~drew/shortgrh/) · [Prior Schoenfeld and Bott-periodicity comparison, §4](../chanpak_log_gap_bott_permanent_20261124/README.md)

## Modulo 11 the quadratic component sees only the outer interval — PROVED

Write $A_a(x)$ for atoms congruent to $a$ mod 11 and $P_a(x)$ for the corresponding prime counts. For every unit $a$ and $x\ge343$,

$$
 A_a(x)=P_a(x)+P_{8a}(x/7)+c_a,\qquad
 c=e_8-e_7-e_3-e_{10}.
$$

Here $e_j$ adds one at residue $j$. The uncorrected union of the two prime lists loses 2, 7, 14, 21, 49 and gains 49, 63, 343. Modulo 11, 343 cancels 2. The inverse of dilation by 7 is 8. Indeed 7 has order 10 in the unit group and $7^5\equiv-1\bmod11$.

Let $\chi(a)=(a/11)$, extended by zero at multiples of 11. The quadratic character is invariant under inversion and $\chi(7)=-1$. The correction satisfies $\sum c_a\chi(a)=0$. Thus exactly

$$
 \sum_{\substack{m\le x\\m\ \mathrm{atom}}}\chi(m)
   =\sum_{x/7<p\le x}\chi(p).
$$

Complete prime-companion pairs cancel. For the principal component they add. The two observables turn the same lists into a difference and a sum.

**Converse transfer.** For each $\epsilon>0$, square-root control $O_\epsilon(x^{1/2+\epsilon})$ of all ten $A_a$ around $(\operatorname{li}(x)+\operatorname{li}(x/7))/10$ is equivalent to the same control of all $P_a$ around $\operatorname{li}(x)/10$. Substitution proves the implication from primes to atoms. For the reverse, solve the displayed relation for $P_a(x)$, then successively at $x/7,x/7^2,\ldots$, stopping with argument below 343. The errors sum to at most a geometric multiple $1/(1-7^{-1/2-\epsilon})$ of their initial majorant. Finite corrections contribute $O(\log x)$.

Equivalently this is the Dirichlet GRH criterion at modulus 11, including the principal character. Under GRH the prime number theorem for each residue has square-root error up to logarithms. In the other direction, character orthogonality, partial summation and the $O(\sqrt{x}\log^2 x)$ contribution from higher prime powers give $\psi(x,\chi)=\delta_\chi x+O_\epsilon(x^{1/2+\epsilon})$, since the error hypothesis holds for every positive $\epsilon$. Its Mellin integral continues $-L'/L$ to $\Re s>1/2$ apart from the prescribed pole at 1. The functional equation reflects the resulting zero exclusion for primitive characters, and the principal character adds only the Euler factor at 11. This equivalence supplies no sharp constant for individual residues. [Dudek, Grenié and Molteni on primes in progressions under GRH](https://sites.unimi.it/molteni/research/papers-pdf/42-molteni-Explicit_short_intervals_for_primes_in_arithmetic_progressions_on_GRH.pdf)

## A torsion test and a CM test at the same modular level — PROVED

Suppose $n$ is in one of the two infinite atom families and $\gcd(n,55)=1$. What can we recover if we suppress the direct test of divisibility by seven? Write $a_n$ and $b_n$ for the normalized weight-two newform coefficients of the first and second elliptic curves respectively.

| Modular curve | Model | Rational torsion | Extra structure |
|---|---|---|---|
| $X_0(11)$ | $y^2+y=x^3-x^2-10x-20$ | $C_5$ | Borel level structure |
| $X_{\rm ns}^+(11)$ | $y^2+y=x^3-x^2-7x+10$ | trivial | Nonsplit Cartan normalizer level structure, CM by discriminant −11 |

The second curve has elliptic conductor 121 even though the modular level structure in its name is at 11. The first has conductor 11. [LMFDB model of $X_0(11)$](https://www.lmfdb.org/EllipticCurve/Q/11/a/2) · [LMFDB model of $X_{\rm ns}^+(11)$](https://www.lmfdb.org/EllipticCurve/Q/121/b/2)

1. For a good prime $p\ne5$, rational $C_5$ injects under reduction, so $a_p=p+1-\#E(\mathbb F_p)\equiv p+1\bmod5$. In particular $a_7\equiv8\bmod5$. By Hecke multiplicativity, at $n=7p$ one has $a_n\equiv8(p+1)\bmod5$. The difference from the prime prediction $n+1$ is $p+7\bmod5$. The predictions coincide exactly at $n\equiv-49\equiv1\bmod5$.
2. For the CM curve the trace at an inert good prime is zero. At a split good prime it is the trace of an algebraic integer of norm $p$ in $\mathbb Q(\sqrt{-11})$. A trace-zero algebraic integer there has norm $11k^2$, so a split prime has nonzero trace. Quadratic reciprocity identifies the splitting character with $(p/11)$. Thus $b_7=0$ and $b_{7p}=0$. At $n$ with $\chi(n)=+1$, nonzero $b_n$ identifies a prime and zero $b_n$ identifies its competing family. At $n$ with $\chi(n)=-1$ both predictions give zero. [Curve and CM data](https://www.lmfdb.org/EllipticCurve/Q/121/b/2)

Together $n\bmod55,\ a_n\bmod5,\ \mathbf1_{b_n=0}$ determine which family contains $n$ for **35 of 40 reduced classes**. For $6,21,41,46,51\bmod55$, both predictions are identical. Both possibilities occur infinitely often in each by Dirichlet's theorem applied to the prime and its scaled residue. For example, 61 and $721=7\cdot103$ both give $(6,2,1)$. The fraction $7/8$ counts residue classes. The value of the modular description is that the same Hecke dilation preserves a torsion congruence and annihilates a CM coefficient.

**General torsion rule.** Let a rational elliptic curve have a rational torsion subgroup of order $d$. Let $r$ and $p$ be distinct good primes prime to $d$, and write $f_n$ for its normalized coefficients. Comparing the prime prediction at $n=rp$ with the semiprime prediction yields

$$
 (r+1)(p+1)-(rp+1)=p+r.
$$

They coincide modulo $d$ exactly for $n\equiv-r^2\bmod d$. Only the subgroup order enters this projection. For example $C_4$ and $C_2\times C_2$ yield the same comparison. The full torsion type would require an additional observable. This shows how a finite group imposes a coefficient congruence. A rule taking these coefficients back to tournament orientations would require a new construction.

## The three exact coefficients around the perfect number — PROVED

Write $E=E_{61}$ and $M=2^{61}-1$. Both neighbors of $E$ vanish in the CM form, while the non-CM torsion congruence separates their values.

| Argument $n$ | $a_n\bmod5$ from $X_0(11)$ | $|b_n|$ from $X_{\rm ns}^+(11)$ |
|---|---:|---:|
| $E-1$ | 0 | 0 |
| $E$ | 2 | 3,037,761,826,151,464,960 |
| $E+1$ | 1 | 0 |

For good primes $p\ne5$, the Hecke recurrence and $a_p\equiv p+1\bmod5$ give $a_{p^j}\equiv1+p+\cdots+p^j\bmod5$ by induction. Multiplicativity gives $a_m\equiv\sigma_1(m)\bmod5$ for $\gcd(m,55)=1$. In particular $a_E\equiv2E\equiv2\bmod5$ by perfectness. At the lower endpoint $v_3(E-1)=3$, so $a_{27}\equiv40\equiv0\bmod5$ divides the coefficient multiplicatively. At the upper endpoint the two certified prime factors have residues 1 and 2 modulo 5, giving $a_{E+1}\equiv(1+1)(1+2)\equiv1\bmod5$. [Certified prime factors of the upper endpoint](../chanpak_fermat_solids_seams_20261122/UPPER-PRIME-PROFILES.md)

For the CM form, every positive multiple of 11 has zero coefficient because the elliptic curve has additive reduction there. Also every $m$ with $\chi(m)=-1$ has zero coefficient. Indeed some inert prime occurs to odd exponent, and its odd prime-power coefficients all vanish by the Hecke recurrence. Here $E-1\equiv0$ and $E+1\equiv2\bmod11$.

At the center, 2 is inert, so $b_{2^{60}}=(-2)^{30}$. The prime $M\equiv1\bmod11$ splits, and
$$
 4M=2{,}829{,}136{,}165^2+11\cdot332{,}942{,}883^2 .
$$
The element $(2{,}829{,}136{,}165+332{,}942{,}883\sqrt{-11})/2$ therefore has norm $M$. The two prime ideals over $M$ are conjugate and the only units are $\pm1$, so the Frobenius trace has magnitude $2{,}829{,}136{,}165$. Multiplication yields the central entry. For every Mersenne prime exponent $e\equiv1\bmod10$ the same zero / nonzero / zero conclusion holds because $E_e\equiv 2^e-1\equiv1\bmod11$ and $v_2(E_e)=e-1$ is even.

**FINITE-EXACT at the two forks.** At heights $25,23$ the coefficient pairs $(a_n,b_n)$ are $(-4,4)$ and $(-1,-9)$. At $1701,1755$ the corresponding pairs are $(32,0)$ and $(20,0)$. Indeed $1701=3^5\cdot7$ and $1755=3^3\cdot5\cdot13$. Both have an inert prime to odd exponent, 7 or 13 respectively. Their CM coefficients agree even as the other trace changes by 12.

These observables can read the three heights even after their numerical values have been suppressed. They assign the same result to every tournament of a given height. To distinguish the two classes at 1755 under extension one must retain additional data about the placement of the extended vertices or marked arc.

## Reproduction

Run **python3 05-knowledge/results/chanpak_1755_schoenfeld_torsion_20261129/schoenfeld_check.py** from the repository root. It enumerates the arithmetic atoms through 100,000, checks the ten coordinate formulas at every integer from 343 through that limit, and computes the two elliptic traces by direct point counting for all odd primes through 1,000 of good reduction prime to 5.
