# What can an orbit count predict after 7 and 21?

**PROVED.** Use the positive nonprincipal adjacency eigenvalue as the number of colors. It is 1 for Petersen, 2 for Hoffman–Singleton and would be 7 at degree 57. Suppose a fixed inventory of templates counts all colorings of its slots, up to arbitrary symmetries of each template. If its first two answers are 7 and 21, **every odd third answer lies between 211 and 579,571,698**. The lower bound for odd answers is attained. Every such odd integer is already a tournament Hamiltonian-path count by the corrected finite certificate. [Hoffman–Singleton](https://doi.org/10.1147/rd.45.0497) · [Corrected tournament prefix through 4,294,967,295](../../../session203/coverage-recertification/README.md)

For diameter two and degree \(d\), the Moore identity is \(A^2+A=(d-1)I+J\). The positive root of \(s(s+1)=d-1\) gives the stated integer palette sizes. The diameter-two degree-two case is the pentagon, with irrational roots, so its role as an odd cycle does not supply a fourth palette value.

## Two observed heights bound every stationary inventory

A template has \(m_i\) distinguishable slots before quotienting, together with an arbitrary subgroup \(G_i\le S_{m_i}\) acting on their positions. A color is individually named. Put
\[
 F(s)=\sum_i\left|[s]^{m_i}/G_i\right|.
\]
The choice of template and its symmetries stays fixed when the palette grows. Different types may have the same slot action. This admits canonical identifications of positions, templatewise arbitrary graph automorphisms and empty templates. If a symmetry originally exchanges templates, take one representative per orbit and its stabilizer on the slots.

There are seven templates because \(F(1)=7\). The number of positions colored red is invariant under every binary-coloring symmetry, giving at least \(m_i+1\) orbits on template \(i\). Therefore \(\sum_i m_i\le F(2)-F(1)=14\). In Burnside's formula for \(F(s)\) an element with \(c\) cycles contributes \(s^c/|G_i|\), and \(0\le c\le14\). By convexity of \(x^{\log_2 7}\) on \([1,2^{14}]\),
\[
 7^c-1\le \frac{7^{14}-1}{2^{14}-1}(2^c-1).
\]
Summing these inequalities gives
\[
 F(7)\le 7+14\frac{7^{14}-1}{2^{14}-1}
       =\frac{3165041044851}{5461}<579571699.
\]
No classification of the permutation groups is used.

For the sharp lower end, write \(a_0\) for the number of templates with zero slots. Write \(u_j\) for the sum of the orbit counts of *surjective* colorings to a fixed set of \(j\ge1\) colors. Decomposing by the actual image gives \(F(s)=a_0+\sum_{j\ge1}\binom{s}{j}u_j\). Hence \(u_1=7-a_0\), \(u_2=7+a_0\), and
\[
 F(7)=196+15a_0+\sum_{j=3}^7\binom7j u_j.
\]
Seven unordered pairs of slots give the lower endpoint 196, since \(F(s)=7\binom{s+1}{2}\). If any template has at least three slots, it has a surjective three-coloring, contributing at least 35 above 196. Otherwise a positive increase costs at least 15 from an empty template. Consequently every odd answer is at least 211. When all groups are trivial, the nonnegative arities with \(\sum 2^{m_i}=21\) give exactly the following possibilities. The tournament masks orient all pairs in increasing order unless their lexicographically indexed bit is set.

| Slot counts in increasing order | Third answer | Tournament order | Tournament mask |
|---|---:|---:|---:|
| 0,1,1,2,2,2,2 | 211 | 8 | 136648350 |
| 0,1,1,1,1,2,3 | 421 | 8 | 35837514 |
| 0,0,0,1,2,2,3 | 451 | 8 | 206431201 |
| 0,0,0,0,0,3,3 | 691 | 9 | 14682435711 |

[Reproduce the four complete template cases and count the paths by literal permutation enumeration](palette_check.py).

Using the *degree itself* as the palette already fails on the two known examples. A template with at least two slots has at least \(\binom{7+1}{2}=28\) orbits at seven colors, by counting color histograms. Thus \(F(7)=21\) would force every template to have zero or one slot. Then \(F(7)-F(3)\) is divisible by four, whereas \(21-7=14\).

## A single distinctness condition makes the third answer arbitrary

**PROVED.** Change the rule to counting proper colorings of graph templates up to their automorphisms. Start with seven types of edgeless two-vertex graphs. Add \(t\) types of complete graphs on seven vertices. The resulting uniform rule at every palette size is
\[
                       F_t(s)=7\binom{s+1}{2}+t\binom{s}{7}.
\]
The first term counts unordered pairs with repetition. The second counts unordered sets of seven distinct colors. Thus \(F_t(1)=7\), \(F_t(2)=21\) and \(F_t(7)=196+t\). Every integer at least 196 appears as the third answer for some such rule. A mere demand for pairwise distinct contacts can make a template invisible on both calibration examples.

What survives is a distinction about evidence. A stationary free-color model cannot predict a new tournament hole with these parameters. Once incidence constraints are allowed, calibration alone is consistent with *every* sufficiently large third answer. To get a Moore-to-Chan–Pak implication one must derive the incidence rule from the actual graph and prove its value is excluded for all tournaments. Existing arithmetic restrictions put a least additional hole on the prime or seven-times-prime axes, already far beyond the finite prefix. [Least-hole restriction](../least_hole_near_twins_20261117/README.md) · [Chan and Pak, §6.5, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf)

## Using an actual degree-two Moore graph as the extra template

Let \(m\ge3\) be odd. The graph \(C_m\) attains the degree-two Moore bound at diameter \((m-1)/2\). Keep the seven unordered pairs and add **one** copy of \(C_m\), counting its proper colorings up to all rotations and reflections. This single geometric addition is invisible at one and two colors. For seven colors the prediction is
\[
 N_m=196+\frac1{2m}\sum_{d\mid m}\varphi(m/d)(6^d-6).
\]
For a rotation whose cycles identify positions modulo \(d\), fixed colorings are proper colorings of the quotient cycle, giving \(6^d-6\) for odd \(d\). This follows by taking the trace of the \(d\)th power of the adjacency matrix of \(K_7\); it also gives zero for \(d=1\). Every reflection of the odd cycle interchanges the endpoints of an edge and fixes no proper coloring. This proves the formula.

**PROVED.** Every \(N_m\) is odd. In the numerator the summand with \(d=1\) vanishes and \(6^d-6\equiv2\pmod4\) for \(d>1\). The other weights sum to \(m-\varphi(m)\), an odd number. Dividing by \(2m\) leaves an odd integer.

A second congruence detects when these candidates reach the composite axis of the first-hole theorem. If \(7\nmid m\), then \(7\mid N_m\) and
\[
 \frac{N_m}{7}\equiv\frac12\left(\prod_{p^e\parallel m}
                (1+e(1-p^{-1}))-1\right)\pmod7 .
\]
Indeed \(6^d-6\equiv7(d-1)\pmod{49}\) for odd \(d\). The weighted mean of \(d\) is
\[
 \frac1m\sum_{d\mid m}\varphi(m/d)d
 =\sum_{e\mid m}\frac{\varphi(e)}{e}
 =\prod_{p^e\parallel m}(1+e(1-p^{-1})).
\]
This proves the congruence. In particular for **every** odd seventh power \(m=t^7\) with \(t>1\) coprime to seven, \(49\mid N_m\). None of these can be the least additional hole. For an odd prime length \(p\ne7\), the same exclusion holds exactly when \(p\equiv1\pmod7\) for the divisibility-by-49 test. Membership in the remaining \(7\)-multiple class is necessary for a composite least hole and entails no nonrepresentation.

For prime lengths the sum simplifies to \(N_p=196+(6^p-6)/(2p)\). Two predictions already exceed the verified contiguous range and have constructive tournament realizations:
\[
\begin{aligned}
 N_{17}&=497842925041=77\cdot23\cdot1301\cdot216071,\\
 N_{23}&=17168048327252431=19961431\cdot860061001 .
\end{aligned}
\]
Each displayed factor is an admissible value in the corrected finite prefix, and taking the ordered join of the corresponding tournaments multiplies their path counts. The odd-cycle experiment therefore produces the right calibration, unbounded odd third labels and a genuine obstruction to the *least* new hole on infinitely many lengths. Two explicit large labels are already attained. The degree-57 graph was never needed to manufacture these numbers. [Finite factor certificates](../../../session203/coverage-recertification/README.md) · [Arithmetic and small dihedral replay](palette_check.py)

**FINITE-EXACT.** Every odd cycle length from three through 57 is eliminated as the source of a *least* additional hole in this model. Through length 13, the actual label belongs to the corrected prefix. For lengths 15,17,…,57 respectively the following proper divisors split the proposed label into two smaller odd integers greater than one, neither equal to 7 or 21:

~~~text
11, 11, 13, 83, 2851633, 5, 3, 49, 11171, 11, 829, 22739,
131, 13, 49, 1093, 101, 13, 211, 19, 13, 43291
~~~

If the label were the least further hole, both factors would be tournament counts and their ordered join would attain it. The divisor at length 57 is 43,291. There is also a direct positive realization above the 64-bit threshold at length 27: its label is the product of 3, 12,047, 5,011, 9,337 and 11,208,773, each in the certified prefix. The least-hole test covers the previously forced induced-cycle lengths through 29 for any degree-57 Moore graph, even though a complete construction of that graph remains open. [Length constraints and scope](../moore57_thirteen_20261125/README.md) · [Exact divisor and factor computations](palette_check.py)

The **first length surviving both this prefix and the prime-or-seven-times-prime test is 65**. At lengths 59, 61 and 63, take the disqualifying divisors 5,951,843, 85,513 and 223 respectively. At length 65 the label is exactly
\[
          7\cdot417628263711911721139531562286671779845528586663 .
\]
To certify its cofactor \(q\) prime, take \(F=2\cdot3\cdot47\cdot163\cdot409\cdot33529\cdot13451359\cdot43941361\). Trial division verifies that the factors are distinct primes. The checker verifies \(F\mid(q-1)\), \(F^2>q\), \(3^{q-1}\equiv1\pmod q\), and \(\gcd(3^{(q-1)/p}-1,q)=1\) for every listed \(p\). For each prime divisor \(r\mid q\), these congruences force the order of 3 modulo \(r\) to be divisible by each \(p\), hence by \(F\). Thus \(r\ge F+1>\sqrt q\), proving primality. Whether the label itself occurs as a tournament path count is open in this calculation.
