# What dyadic representation counts remember about shape and dimension

**PROVED.** For every fixed simplex rank, one can count all residues of simplex numbers and of their independent sums modulo every power of two. Doubling a rank preserves these normalized counts. Thus ranks 3 and 6 are locally interchangeable, as are 18 and 36. For the latter pair, forcing a common index first changes the distribution modulo 4. A separate finite-difference calculation realizes the Nim box of index 56 on the same simplex polynomials. [Mixed simplex ranks and the first hole 61](../prime_cycle_surfaces_20261207/DIMENSIONS.md) · [Nim and the monomial box](SOCLE.md)

## One rank

Write $B_d(x)=\binom{x}{d}$ and $S_d(n)=B_d(n+d-1)$ for $d\ge1$. Translation preserves normalized Haar measure on $\mathbb Z_2$. Write $U_s$ for uniform probability on $2^s\mathbb Z_2$. Its projection modulo $2^h$ gives each residue divisible by $2^{\min(s,h)}$ probability $2^{-h+\min(s,h)}$.

For each $j=0,\ldots,d-1$ take the least $k_j\ge0$ such that $j$ is the unique root among $0,\ldots,d-1$ with its residue modulo $2^{k_j}$. Equivalently, $k_j$ is the bit length of $\max(j,d-1-j)$, with bit length zero at zero. Define
$$
s_j=k_j-v_2\left(d\binom{d-1}{j}\right).
$$
For a uniform dyadic input $X$ the exact output law is
$$
\mathcal L(S_d(X))=\sum_{j=0}^{d-1}2^{-k_j}U_{s_j}. \tag{1}
$$

**Proof.** Set $a=\lfloor\log_2 d\rfloor$. Every residue modulo $2^a$ contains one or two roots. A residue containing two splits into two children containing one root each. These are exactly the terminal root cylinders $j+2^{k_j}\mathbb Z_2$, including the singleton-root case $d=1$. On this cylinder write $x=j+2^{k_j}y$. Factoring the falling factorial at its simple root gives
$$
B_d(x)=\frac{(-1)^{d-1-j}2^{k_j}}{d\binom{d-1}{j}}\,
 y\prod_{i\ne j,\ 0\le i<d}\left(1+\frac{2^{k_j}}{j-i}y\right).
$$
Every fraction inside the product is even in $\mathbb Z_2$. The map after the prefactor is $y+2P(y)$ for some $P\in\mathbb Z_2[y]$. Its divided difference at distinct inputs is odd, so it induces a permutation at every finite precision. Taking $y=1$ also gives $s_j\ge0$ by integrality. The image of each cylinder therefore has law $U_{s_j}$, proving (1).

For an exact finite interpretation, use $n$ in a full period of length $2^{h+a}$ at precision $h\ge1$. Indeed $v_2\binom{2^{h+a}}{i}=h+a-v_2(i)\ge h$ for $1\le i\le d$, by writing the coefficient as $(2^{h+a}/i)\binom{2^{h+a}-1}{i-1}$. Vandermonde's identity then gives periodicity. Direct counts divided by this period are the probabilities in (1).

## Which ranks look alike?

**PROVED.** Doubling the rank replaces $j$ by $2j$ and $2j+1$. Each new isolation depth is $k_j+1$. The binary factorial formula $v_2(m!)=m-s_2(m)$ gives
$$
v_2\binom{2d-1}{2j+r}=v_2\binom{d-1}{j},\qquad r=0,1,
$$
where $s_2$ counts binary ones. Thus each old term of (1) splits into two equal halves at the same output exponent.

For odd ranks $d=2^a+1$, $a\ge1$, the endpoints $0,2^a$ have $k=a+1$ and $s=a+1$. The interior root $j$ has $k=a$ and $s=v_2(j)$. In particular
$$
\mathcal L(S_{2^a+1}(X))=\sum_{b=0}^{a-1}2^{-b-1}U_b+2^{-a}U_{a+1}.
$$
The missing component $U_a$ occurs for Fermat primes and for composite ranks such as 9. The exponent controls this profile.

| Ranks | Exact measure |
|---|---|
| $1,2,4,8,\ldots$ | $U_0$ |
| $3,6$ | $(U_0+U_2)/2$ |
| $18,36$ | $U_0/2+U_1/4+U_2/8+U_4/8$ |
| $19,25$ | $U_0/4+U_1/8+5U_2/16+U_3/8+U_4/16+U_5/8$ |

**PROVED using a CITED result.** Reversing all binary digits of $d$ preserves the whole measure (1), explaining the last row. The valuation of $B_d(n+d)$ is $s_2(d)-[s_2(n+d)-s_2(n)]$. The frequency distribution of the bracket is invariant under binary reversal of $d$, and $s_2(d)$ is preserved. On each valuation shell, (1) assigns equal measure to all unit classes at any fixed precision. Thus equality of valuation distributions implies equality of all residue distributions. [Morgenbesser–Spiegelhofer, *A reverse order property of correlation measures of the sum-of-digits function*](https://dmg.tuwien.ac.at/spiegelhofer/files/2012_Morgenbesser_Spiegelhofer.pdf)

## Sums, a tied pair and the polygonal axis

**PROVED.** For independent $X_i$ and simplex ranks $d_i$, draw independent shifts $s_i$ with the weights in (1). Then $\sum_i S_{d_i}(X_i)$ has conditional law $U_{\min_i s_i}$. This follows because adding an element of a subgroup preserves the uniform measure on that subgroup, and the subgroups are nested. In particular the four independent ranks $3,6,18,36$ have law
$$
\tfrac{15}{16}U_0+\tfrac3{64}U_1+\tfrac1{64}U_2.
$$
The fifth rank 2 makes the full sum exactly uniform at every dyadic precision. Even the base ranks $2,3,6$ already have this property. The first integer hole 61 therefore has the same normalized dyadic count as every represented target. Five independent tetrahedral summands have law $(31U_0+U_2)/32$. The known dyadic laws of the dodecahedral and icosahedral atoms agree with the tetrahedral law, so any replacements by these two solids preserve the same five-term dyadic factor. The octahedral atom instead makes the result uniform. Integer size and diameter constraints carry additional information. [Four noncube Platonic families, §4](../lagrange_pollock_binary_platonic_node_densities_20261210.md) · [Center-free diameter bound for five tetrahedral indices](../cauchy_pollock_intrinsic_diameter_gap_five_elevenths_20261211.md)

**PROVED for all five Platonic shapes.** For a sum containing $u\ge1$ atoms chosen from the tetrahedral, icosahedral and dodecahedral families and $c\ge1$ cubes, with all inputs independent, set $m=u+c$. At every precision $h\ge2$ its normalized density $2^h\Pr[\mathrm{sum}\equiv n\pmod{2^h}]$ is
$$
1+2^{1-m}\cos(\pi n/2).
$$
Indeed the first $u$ terms give $(1-2^{-u})U_0+2^{-u}U_2$. In the $U_2$ component only the sum of cubes modulo 4 matters. One cube has probabilities $(1/2,1/4,0,1/4)$ there, so the three nontrivial Fourier coefficients at frequencies $1,2,3$ are $1/2,0,1/2$. Taking the $c$th powers and inverting gives the formula. An independent octahedral summand makes every target uniform. With $c=0$ and $u\ge1$ the law is $(1-2^{-u})U_0+2^{-u}U_2$ at all depths.

Pure sums of $c\ge1$ cubes have a different exact recursion. If $\nu_c$ denotes their law, $V$ is uniform on the odd coset and $[8]$ means multiplication by eight, then
$$
\nu_c=\tfrac12 V+(\tfrac12-2^{-c})U_1+2^{-c}[8]_*\nu_c.
$$
Cubing permutes the odd classes at all depths, since $x^3-y^3$ has the same valuation as $x-y$ for odd $x,y$. Conditional on any parity pattern containing an odd input, one uniform odd cube makes the sum uniform on its prescribed parity coset. The all-even input pattern gives the last summand. Thus two cubes cover every dyadic residue and one cube misses 2 modulo 4. The scaling recursion also determines every finite-precision count of pure cube sums.

**FINITE-EXACT.** Under a common index $n$, $S_d(n)$ is odd exactly when $(n-1)\mathbin{\&}d=0$, by the binary factorial formula or Lucas' theorem. Since $18=16+2$ and $36=32+4$ have disjoint supports, their parities are independent even on one clock. The chance that their sum is odd is $3/8$ in both experiments. At modulus 4 the probability vectors, ordered by residue $0,1,2,3$, are
$$
\tfrac1{32}(13,6,7,6)\quad\text{(common index)},\qquad
\tfrac1{32}(11,6,9,6)\quad\text{(independent indices)}.
$$
The common-index count uses all 128 inputs in a period. Adding an independent triangular number masks this difference at every precision.

**PROVED for polygonal numbers.** Write $P_m(n)=n+(m-2)\binom n2$ for $m\ge3$. If $m$ is odd, both substitutions $n=2y+r$, $r=0,1$, give an odd linear coefficient and an even quadratic coefficient. Each is a bijective isometry onto $\mathbb Z_2$. If $m\equiv2\pmod4$, write $P_m(n)=\alpha n^2+(1-\alpha)n$ with $\alpha=(m-2)/2$ even, giving the same law $U_0$. If $4\mid m$, then $\alpha$ is odd and
$$
P_m(n)=\alpha(n+b)^2-\alpha b^2,\qquad b=(1-\alpha)/(2\alpha)\in\mathbb Z_2.
$$
Consequently the least number of independent terms needed to cover every residue at every dyadic precision is **one** for $4\nmid m$ and **four** for $4\mid m$. For the latter case, any fixed number of terms reduces by an affine target change to the same number of squares. Three squares miss 7 modulo 8. Four squares cover $1,2,3,5,6,7\bmod8$ with an odd coordinate (use squares $0,1,4$). From precision $h\ge3$, adding $2^{h-1}$ to that coordinate flips the next output bit. Remove powers of four from any nonzero target to finish, and take all zeros for zero. Every simplex rank, by contrast, reaches all dyadic residues with one term: any cylinder with $s_j=0$ suffices, and $\binom dd=1$ guarantees one in (1). The difference tests the two operations on figurate numbers. [Polygonal shape versus simplex rank in the support filtration](../prime_cycle_surfaces_20261207/SUPPORTS.md)

## Why the mixed arithmetic observable has length 56

**PROVED.** Work with periodic functions over $\mathbb F_2$. On an independent coordinate put $f_j(x)=\binom{x}{j}\bmod2$ and $\Delta f(x)=f(x+1)-f(x)$. Pascal's identity gives $\Delta f_j=f_{j-1}$ with $\Delta f_0=0$. The functions $f_0,\ldots,f_c$ are independent by evaluating on $0,\ldots,c$, which gives a unit triangular matrix. The shift from $B_d$ to $S_d$ can be made separately in every coordinate.

For $d_i=2,3,6,18,36$ let $L=\sum_i\Delta_i$ and
$$
F(\mathbf x)=\prod_i\Delta_i^2 f_{d_i}(x_i)=\prod_i f_{d_i-2}(x_i).
$$
The span of all coordinate differences of $F$ is the tensor product of the five single-coordinate chains. Sending $z_1^{e_1}\cdots z_5^{e_5}$ to $(\Delta_1^{e_1}\cdots\Delta_5^{e_5})F$ identifies multiplication by $\sum_i z_i$ in the monomial box with $L$ on this span. The caps $0,1,4,16,34$ have disjoint bits and sum to 55, so the top multinomial coefficient is odd. Hence $L^{55}F=1$ identically and $L^{56}F=0$. On the additive parity observable $A(\mathbf x)=\sum_i f_{d_i}(x_i)$ instead, every positive difference order acts one coordinate at a time. Here $L^{36}A=1$, the unique largest rank contributes, and $L^{37}A=0$. This gives two testable outputs on the actual simplex functions and specifies how to recover the full Jordan model. [Jordan decomposition and Nimbers](SOCLE.md)

**Replay.** Run `python3 simplex_dyadic.py` in this directory. It compares (1) to complete-period integer counts, checks independent convolutions, all five Platonic shapes and the tied pair, and exhausts the polygonal budget test at specified finite depths.
