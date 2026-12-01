# Thirty-two masks: square-sum births, Fermat polygons and a genus obstruction

**PROVED and FINITE-EXACT, December 1, 2026.** This is a dictionary between specified bits, not an equivalence of the square-sum or Chan–Pak existence problems. It uses no completeness claim about idoneal, Fermat, or Wieferich primes.

## 1. The bit chart respects when the square-sum graphs acquire their data

Write $F_i=3,5,17,257,65537$ for the five known Fermat primes in order. Their 32 subset products include the empty value 1, not a polygon. If a sixth Fermat prime $P$ is found, the 32 products multiplied by $P$ are all genuine new odd constructible polygon sizes. The appropriate group law on the five labels is multiplication **of squareclasses**, or symmetric difference of subsets, not ordinary integer multiplication. [Wantzel](https://www.numdam.org/item/JMPA_1837_1_2__366_0/) · [Earlier Fermat and Mersenne tournament controls](../polygon_mersenne_apex_gewirtz_20261201/README.md).

In the square-sum graphs $Q_n$ for $n\le32$, record the parity of circuit contacts of the six labels $k=2,\ldots,7$ with $x+y=k^2$. The parity on $k=3,5,7$ sums to zero because these labels cross the even/odd vertex cut. Thus the label space has at most five independent bits. The [inherited exact circuit census](../square_sum_fano_moore_trades_20261129/README.md) gives this filtration-compatible basis, now paired to the five Fermat choices:

| First $n$ where the bit is available | Chosen cycle signature (odd roots) | Polygon toggle |
|---:|---|---:|
| 15 | 235 | 3 |
| 19 | 26 | 5 |
| 20 | 246 | 17 |
| 25 | 347 | 257 |
| 29 | 2567 | 65537 |

The replay obtains the spaces from forest potentials: for each edge XOR its colour with the two potentials at its endpoints. This generates all circuit signatures and verifies the displayed nested basis. At $Q_{29}$ all 32 states already have individual simple-cycle witnesses by the inherited enumeration. At $Q_{32}$ the inherited first Hamiltonian cycle is unique up to reversal and rotation, and has **zero** signature; its edge counts are $(0,2,4,6,12,8)$. There is no natural assignment of one distinct mask to each of the first 32 graph orders. Its genuine filtration appears in five rank jumps, and Hamiltonicity is not preserved by this map. [Earlier 32-site microcosm](../microcosm_squaresum32_metagraph_selector_20261116/SQUARESUM32.md).

One other 32 in the repo is the [inverse-pair lift from $\mathbb F_{32}$ to $\mathbb F_{1024}$](../hyperelliptic_kernel_catalan_20261129/README.md): $2^5=-1\bmod11$, so five squarings interchange the roots within every inverse pair of eleventh roots, while ten squarings fix the roots. The five pairs form one cyclic orbit under squaring. On the 32 choices of pair signs, the only nonzero linear readout invariant under cycling the five coordinates is **total parity**. After identifying the five choice coordinates, this is exactly the Legendre readout at 163 below. The powers of 2 in the two constructions record different operations, not an identification of their fields or graphs.

## 2. Thirty-two genera, but a sixth Fermat prime supplies only four of them

Let $N=2^{32}-1=\prod F_i$. For a prime $q\equiv1\bmod4$ outside the five, the negative fundamental discriminant $D_q=-qN$ has signed prime discriminants $-3,5,17,257,65537,q$. Genus theory gives 32 genera. Consider the map from the 32 squarefree divisors of $N$ to genera via products of ramified prime ideals. Its $5\times5$ binary matrix, in the first five genus coordinates, is $R+\operatorname{diag}(b)$, where $b_i=1$ for $(q/F_i)=-1$, and
$$
R=\begin{pmatrix}
0&1&1&1&1\\
1&0&1&1&1\\
1&1&0&0&0\\
1&1&0&0&0\\
1&1&0&0&0
\end{pmatrix}.
$$
Indeed, on a ramified ideal at $F_i$ the other prime-discriminant characters evaluate by the corresponding Legendre symbols; the missing entry is determined by the product-one relation. Quadratic reciprocity makes these five rows symmetric, and $F_j\equiv2\bmod F_i$ for $i<j$ gives every displayed off-diagonal. The first five diagonals start even and toggle with $b_i$. The sixth genus coordinate is redundant. [Fouvry and Klüners on genus and Rédei matrices](https://math.uni-paderborn.de/fileadmin-eim/mathematik/AG-Computeralgebra/Publications-klueners/ranks.pdf).

Exactly **7 of the 32** possible added Legendre vectors give an invertible matrix. Across all vectors the kernel orders $1,2,4,8$ occur $7,14,9,2$ times. The complete check is only 32 binary matrices. The Chinese remainder theorem partitions the reduced residue classes with $q\equiv1\pmod4$ modulo $4N$ into 32 equally sized bins, one for each vector. Thus the seven successful types are genuine arithmetic progressions, not seven names pulled from a list. The least admissible prime supplying an invertible matrix is **29** ($q=13$ fails and $17$ is already a factor). This creates a faithful copy of the square-sum five-bit filtration inside the genus group of $D_{29}=-124554051555$. The fact that the first full square-sum rank appears at 29 is a coincidence of thresholds; the explicit toggle map is the structural connection.

A hypothetical additional Fermat prime $P$ is very different from 29. Its added vector is always $(1,1,0,0,0)$, so the matrix has **rank 2**, kernel generated by toggling $(3,5)$, $(17,257)$ and $(17,65537)$. Thus the 32 new polygon orders $P\cdot M$ reach **only four of the 32 genera**, eight polygon choices per attained genus. Multiplying by the ramified class of $P$ is just a fixed genus translation. This obstruction holds regardless of the index of the sixth prime; it does not predict that such a prime exists. The known base-2 Wieferich prime 1093 gives another case, with vector $(0,1,1,1,1)$ and rank 4: 16 genera, two choices per genus, with simultaneous toggle of all four factors other than 3 invisible. The other base-2 example 3511 is $3\bmod4$, so adjoining its signed prime discriminant to this particular basis gives a **real** quadratic field, not another imaginary idoneal example.

**A faithful genus chart is not an idoneal chart.** At $q=29$, the following 16 primes split in all six signed discriminants:
$$
349,631,1039,1861,2311,2371,2971,3061,3319,4201,4591,4639,5011,5419,5881,6379 .
$$
Choose both prime ideals over each. They give 32 distinct nonprincipal classes in the principal genus. For different norms $\ell,m$, equality of two such ideal classes would give an integral principal ideal of norm $\ell m\le6379^2<|D_{29}|/4$, by multiplying the first ideal by the conjugate of the second. In this range norms of algebraic integers are integer squares (the nonzero coefficient of $\sqrt D$ already exceeds the bound). For the two conjugate primes over the same norm, equality would make the square of one of the prime ideals principal, but its only possible generator of that norm is $\pm\ell$, whose ideal instead has one factor of each. This gives at least 33 classes per genus and $h(D_{29})\ge1056$, without evaluating the class number. Invertible Rédei matrix excludes 4-torsion but does not remove odd-order information. By comparison, the repository's idoneal examples 1365 and 1848 have 16 classes in the orders of discriminants $-5460,-7392$, all ambiguous. At 163 the field has $h(-163)=1$, but the order used for Euler idoneality has $h(-652)=3$: **163 itself is not idoneal**. [Prior class-group atlas](../binary_information_class_groups_largest_anomalies_20261017.md) · [Idoneal genera and the order criterion](https://doi.org/10.1016/j.jpaa.2025.107974).

## 3. The Wieferich probe and the 163 probe retain different details

For a unit $a$ define the Fermat quotient $Q_p(a)=(a^{p-1}-1)/p\bmod p$. It converts multiplication into addition. Consequently an explicit vector of five quotients gives a readout of each subset product, not just a test on isolated integers. Exact modular multiplication yields:

| Probe prime $p$ | $Q_p(F_i)$ in order $i=0,\ldots,4$ | Distinct subset quotients | Distinct residues mod $p$ |
|---:|---|---:|---:|
| 1093 | 312, 1033, 596, 446, 600 | 32 | 32 |
| 3511 | 7, 1398, 2950, 3267, 700 | 32 | 32 |
| 163 | 65, 2, 151, 139, 0 | 16 | 28 |

At 1093 and 3511, $Q_p(2)=0$ but all 32 subset products are distinguished by their Fermat quotients alone. The order of 2 is respectively 364 or 1755; the valuation of $2^{p-1}-1$ is exactly two by the next nonzero digits 487 and 51. This concerns these primes and this set, not a general consequence of Wieferich behaviour. [Crandall, Dilcher and Pomerance](https://www.reed.edu/physics/faculty/crandall/papers/S0025-5718-97-00791-6.pdf) · [Earlier perfect-number Wieferich phases](../chanpak_perfect_wieferich_seams_20261122/PROOF.md).

At 163 every $F_i$ is a quadratic nonresidue, so its quadratic probe reports only total parity. The 163 Fermat quotient forgets precisely the 65537 toggle. In fact **65537 is the unique lift of 11 modulo $163^2$ satisfying $a^{162}\equiv1\pmod{163^2}$**: write $65537=11+163\cdot402$ and use $Q_p(a+pt)=Q_p(a)-t/a$. Here $Q_{163}(11)=81$ and $402/11=81\bmod163$. The next digit is 105; thus $163^2$ but not $163^3$ divides $65537^{162}-1$. Retaining *both* the residue and the Fermat quotient, or equivalently the residue modulo $163^2$, recovers all 32 states. In the filtration chart that lost bit is exactly the fifth one, born at $Q_{29}$. This gives a concrete example of what a binary classification can miss even when all 32 underlying states are available.

Run **node replay.js** for the circuit-space births, modular valuations, 32-matrix rank profile, witnesses for the large principal genus, and reduced-form checks for the smaller controls.
