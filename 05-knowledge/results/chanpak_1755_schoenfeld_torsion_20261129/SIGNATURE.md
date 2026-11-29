# Which disjoint cycles pay for the gain of two?

**FINITE-EXACT.** Let \(s_b(T)\) be the number of unordered collections of \(b\) pairwise vertex-disjoint directed odd cycles of length at least three, with cycles counted up to rotation. For the ten- and eleven-site tournaments in this fork, the odd-cycle formula gives
\[
 H(T)=1+2s_1(T)+4s_2(T)+8s_3(T).
\]
The two contact responses have different signed contributions in every column. [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/abs/2307.05569)

| Physical flip | Change in single cycles | Change in disjoint pairs | Change in disjoint triples | Change in paths |
|---|---:|---:|---:|---:|
| Center to first 1755 exit | 23 | 6 | −2 | 54 |
| Center to second 1755 exit | 41 | −5 | −1 | 54 |
| First route after common contact 238 | 41 | 6 | −13 | 2 |
| Second route after common contact 238 | 55 | −39 | −12 | −142 |

On the first route the apex increases the single-cycle difference by 18, leaves the disjoint-pair difference at six, and removes eleven further disjoint triples from the signed difference. Its correction to the gain is exactly \(2(18)-8(11)=-52\). On eleven sites the positive contributions 82 and 24 then cancel all but two of the negative contribution 104. A model keeping only individual odd cycles and their pairwise **counts** misses the unit. The full disjointness relation among individual cycles retains the triple information.

The apex introduces precisely the same twelve labeled cyclic triangles at all three corners. More generally, reversing an old arc changes the cyclic status of its triangle with the apex exactly when the apex has opposite comparisons to its endpoints. Thus the entire new triangle list agrees across this fork precisely when the three contact bits at 2, 3, and 7 agree. This holds for 256 of the 1024 masks. Mask 238 beats all three sites. On the first route the triangle on \(2,3,9\) becomes transitive and the triangle on \(2,3,6\) becomes cyclic. On the second route the triangles on \(0,2,7\) and \(2,7,9\) become transitive, while those on \(2,3,7\), \(2,4,7\), \(2,5,7\), and \(2,6,7\) become cyclic. These trades are identical before and after adding the apex. The list of *changes* in three-point tests alone therefore gives the same signal at two different gains. What changes is the surrounding configuration with which those triangles coexist. Run `python3 -B fork_packings.py` in this directory for the counts of odd cycles of each length and all three packing counts. [Cycle and packing recursions](fork_packings.py)

## An exact prime-density interpretation of this fork

**PROVED from the independent-square-class construction.** Choose fixed integers \(x_0,\ldots,x_{10}\) whose 55 pairwise differences and \(-1\) have independent square classes. This is possible by giving each difference a private odd prime of valuation one using CRT. Among suitable primes \(p\equiv3\pmod4\), the 55 quadratic signs give all labeled tournaments equally often by multiquadratic Chebotarev. For each triple of indices use the fixed elliptic curve \(y^2=\prod (x-x_i)\) on that triple. Its reduction lacks an element of order four exactly when the triple is cyclic. A concurrent result reconstructs unmarked path and cover counts on every induced subset from the full labeled list of those tests. [Torsion signatures and module reconstruction](../torsion_signatures_a000568_20261129/README.md) · [Local halving, modular coefficients and density](TORSION.md)

Condition on the original ten sites having precisely the displayed center orientation. The new ten comparison signs are independent, hence each contact mask has conditional density \(1/1024\). Flip just the square-class character on \(\{2,3\}\), or just that on \(\{2,7\}\), to define the two companion Frobenius classes while retaining every new contact. The census gives an exact conditional density **1/1024** of masks for which either companion differs from the center by two. Those primes belong to mask 238 and the first companion has the unit. Each of these three complete orientations separately occurs at relative density \(2^{-55}\) among primes congruent to three modulo four. This statement concerns sets of primes with prescribed Frobenius; it imposes no joint bounds on distances between the three primes.

Within these three orientations, two elliptic curves suffice to recognize the center and the two exits. Record failure to have a point of order four, first on the curve for \(\{2,3,6\}\), then on the curve for \(\{2,5,7\}\). The resulting bits are \((0,0),(1,0),(0,1)\). Two Boolean probes are minimal for three possibilities. The probes recognize the branch. The full configuration of compatible cycles explains its change of height.

## Why the two kinds of fork have different correlations

**PROVED for the independent-sign prime model and the uniform labeled tournament.** For an unordered edge \(e\) write \(G_e(T)=H(T^e)-H(T)\). Its mean over the uniform model is zero by reversal of that edge. For two edges \(e,f\) the covariance is nonnegative. Its value depends on whether the two edges meet. The two marked edges at the 25 corner are disjoint, whereas the two upward edges at 1701 meet at site 2.

In the Walsh expansion of \(H\) on edge signs, the nonconstant support consists of linear forests with all component path lengths even. If a forest has \(k\) edges and \(c\) nontrivial components, its Fourier coefficient has absolute value \(h_{kc}=2^{c-n+1}(n-k)!\). Indeed expanding each Hamilton-path indicator gives monomials on subsets of a spanning path. Reversing an odd-length component cancels the two orders, while an even-length component doubles the coefficient. Contract the components to order the \(n-k\) remaining blocks. [THM-848, Hamiltonian-path Walsh expansion](../../../01-canon/theorems/THM-848-hamiltonian-path-walsh-needle-stalk.md)

The forests at \((k,c)\) number
\[
 N_{kc}=\frac{n!}{(n-k-c)!\,c!\,2^c}\binom{k/2-1}{c-1},
\]
by composing the half-lengths and distributing vertex labels. Flipping \(e\) multiplies by \(-2\) precisely the Fourier terms containing \(e\). Orthogonality therefore gives \(\operatorname{Cov}(G_e,G_f)=4\sum_{F\supseteq\{e,f\}}h_{|F|,c(F)}^2\). To evaluate it, multiply each \(4N_{kc}h_{kc}^2\) by the fraction in the applicable row and sum. Here \(k\ge2\) is even, \(1\le c\le\min(k/2,n-k)\).

| Edge pair | Fraction |
|---|---|
| Same edge | \(k/\binom n2\) |
| Distinct with a shared endpoint | \((k-c)/(n\binom{n-1}2)\) |
| Disjoint | \((\binom k2-k+c)/(3\binom n4)\) |

Every component path contributes its length minus one incident pairs. All other edge pairs of the forest are disjoint. At order six, the population correlation for the disjoint pair on the small square is \(1/24\). At order ten the incident-pair correlation applicable to the 1701 fork is \(95689/1510528\), compared with \(27903/2643424\) for disjoint edges at the same order. By Chebotarev these are also exact average correlations over the fixed-root arithmetic realization above, conditioning only on \(p\equiv3\pmod4\). Conditioning further on a particular 1701 or 25 center changes the sample. [Moment evaluation](fork_covariance.py)

## One rational torsion type suffices for all tournament sizes

**PROVED.** For each \(n\ge3\) there are fixed distinct integers \(x_1,\ldots,x_n\) with the following two properties simultaneously.

1. Every one of the \(\binom n3\) curves \(E_{ijk}:y^2=(x-x_i)(x-x_j)(x-x_k)\) has rational torsion **exactly** \(C_2\times C_2\).
2. Among good primes \(p\equiv3\pmod4\), the quadratic comparisons of the same \(n\) integers realize every labeled tournament at relative density \(2^{-\binom n2}\). The local order-four tests of these fixed curves therefore realize every cyclic-triangle signature and every Hamilton count available at order \(n\).

Start with the private primes for the pair differences in the CRT construction above. For each triple independently choose a further, distinct prime \(l\equiv19\pmod{24}\), disjoint from the pair primes. Such primes exist by Dirichlet's theorem. Prescribe the residues of that triple's three integers at \(l\) to be \(-1,0,1\) in the fixed index order. These extra congruences are mutually compatible by CRT and leave all the original odd valuations unchanged.

At its private prime the triple has good reduction \(y^2=x^3-x\). Since \(l\equiv3\pmod4\), the summands \(\chi_l(x^3-x)\) at \(x\) and \(-x\) cancel, giving exactly \(l+1\) points. This order is four modulo eight and two modulo three. Good reduction injects the rational prime-to-\(l\) torsion. The three rational nonzero 2-points already give \(C_2^2\). The other three noncyclic Mazur types have order divisible by eight or three, so this one local count excludes all of them. This proof works at a different private prime for each curve. For the joint tournament distribution, only the independent pair differences and the independent sign of \(-1\) enter Chebotarev, and the finite exceptional primes have density zero. [Mazur's rational torsion classification](https://www.numdam.org/articles/10.1007/BF02684339/) · [Unrestricted independent-sign construction](../torsion_signatures_a000568_20261129/README.md)

In particular the entire 1701 fork, including its externally selected gain two, admits an arithmetic encoding by 165 fixed rational curves **all of the same torsion type**. What varies at the realizing primes is which 2-points acquire halves over the residue field. This identifies the group operation responsible for the tournament data and separates it from a count of group names. For the density of local triangle types on a *single* curve, the global torsion type can still impose the genuine restrictions proved in the [torsion-density theorem](TORSION.md).

**FINITE-EXACT example at ordinary small primes.** In the labeled order \(0,\ldots,10\), take the eleven integers
\[
 (0,675372,684861,497904,394005,464333,1053754,341060,207149,1008818,194822).
\]
The 55 valuation vectors of their absolute pair differences have binary rank 55, so adjoining the sign of −1 raises the rank to 56. For each of the 165 triple curves direct point counting finds a good prime between 5 and 113 inclusive with order four modulo eight and prime to three. Thus every triple curve has rational torsion exactly \(C_2^2\), and the prime-density conclusions apply to this very tuple. Take \(i\to j\) when \(x_j-x_i\) is square mod \(p\). The actual reductions give

| Prime | Height | Changes from the 103 orientation | Order-four failure bits on 236 and 257 |
|---:|---:|---|---|
| 103 | 15,665 | none | 0, 0 |
| 83 | 15,667 | reverse only the arc on 2 and 3 | 1, 0 |
| 79 | 15,523 | reverse only the arc on 2 and 7 | 0, 1 |

Here 236 and 257 denote triples of vertex labels. Thus comparing the same rational curves at **103 and 83** gives the +2 physical flip, and comparison at **103 and 79** gives its −142 companion. The residues at the three primes were found by embedding the marked tournaments in the corresponding Paley tournaments. CRT lifts of the residue labels supplied the displayed small integers. [Exact rank, rational torsion, local bit and Hamilton-count certificates](prime_fork.py)
