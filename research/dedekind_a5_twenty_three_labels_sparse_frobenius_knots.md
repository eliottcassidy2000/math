# A5 Frobenius knots: twenty-three labels and a sparse virtual read

This extends [Euler's small-orbit rational span](https://github.com/eliottcassidy2000/translations/commit/c3a3aab696f644c0a24b28cbbda024c7599f9a79), [Shannon's S4 budget](https://github.com/eliottcassidy2000/math/commit/d30adf2257a8ea2677d571b0184e49388ff3664d), and [Gauss's affine sparse shift](https://github.com/eliottcassidy2000/math/commit/07dc60fffafa42a35fe8d827e2d1183b850571d5) to the simple icosahedral group. For an \(A_5\) extension the smallest proper coset-register budget for the rational-span criterion is **23**. Subtracting two from each fixed-label count then permits a sparse one-sided prime-knot criterion that ignores the order-three class, of density one third, without Artin holomorphy.

## The exact positive register

Let L/Q be Galois with \(G=A_5\). The two 5-cycle classes have identical fixed-label counts in permutation representations, since taking a power coprime to the cycle order preserves fixed labels. Use the class order \(1,2,3,5\); the latter means either order-five class. The nontrivial proper coset options are
\[
\begin{array}{c|c}
H & \big(\chi_{G/H}(1),\chi_{G/H}(2),\chi_{G/H}(3),\chi_{G/H}(5)\big)\\ \hline
A_4&(5,1,2,0)\\
D_{10}&(6,2,0,1)\\
S_3&(10,2,1,0)\\
C_5&(12,0,0,2)\\
V_4&(15,3,0,0)\\
C_3&(20,0,2,0)\\
C_2&(30,2,0,0).
\end{array}
\]
The class sizes are 1,15,20,12,12, and fixed counts are \(|C_G(g)|\cdot|g^G\cap H|/|H|\). For exhaustiveness, A5 has no index 2,3,4 subgroup by simplicity, since the coset action would be an injection into a symmetric group of order less than 60. Its index-five subgroups are abstractly A4 by embedding into S5 and taking a point stabilizer in the unique index-two image A5. The subgroups of order 6 and 10 normalize a C3 or C5 respectively by Sylow, and those normalizers have exactly orders 6 and 10. There are no order-four elements, so the subgroups of order four are Klein. The other proper orders are prime or trivial.

The register \(Y=G/A_4\sqcup G/D_{10}\sqcup G/C_5\) costs 23, has weights \((23,3,2,3)\) and pole baseline \(3P\). Directly from the table,
\[
\operatorname{reg}=4\chi_{G/A_4}+2\chi_{G/D_{10}}+3\chi_{G/C_5}-8\cdot1.
\]
Put \(A=\zeta_{L^{A_4}}\), \(D=\zeta_{L^{D_{10}}}\), \(C=\zeta_{L^{C_5}}\). The resulting identity is
\[
\zeta_L\,\zeta^8=A^4D^2C^3.
\]
In particular if the tested positive product ADC has no zeros in Re s>1/2, neither can \(\zeta_L\): the extra \(\zeta^8\) on the left has no pole there except at 1, so no separate RH assumption about ζ is needed. This observation applies to any similarly oriented denominator identity. The reverse direction follows by Aramata–Brauer.

For minimality allow the trivial character free. Subtract a row's fourth coordinate from its first three, so the target is \((60,0,0)\). The rows of cost 5,6,10,15 all satisfy q_0=5q_1. The row of cost 20 can only be used alone under cost 23 and has q_2=2; cost 30 is out. The row of cost 12 has last pair \((-2,-2)\) and can be joined by at most one of the rows of cost 5,6,10. Their last pairs \((1,2),(1,-1),(2,1)\) are not proportional to it, so none of these pairs can produce the target. Repeated rows add nothing. This proves the 23-label minimum for this character-span criterion, not for arbitrary analytic tests.

## Safe sparsification without asserting quotient holomorphy

Subtract two trivial labels virtually. The reduced weights are
\[
(21,1,0,1)
\]
and the new baseline is \(P\). The exact one-sided criterion is the eventual bound, at good positive-weight primes P,
\[
\sum_{p\le P,\ {\rm good}} w(\operatorname{Frob}_p)\log p
\ge P-O_L(\sqrt P\log^2(2P)).
\]
Chebotarev gives density 2/3 for the retained primes. Their weights are already determined by the factorization of the degree-five polynomial: the good cycle types are \(1^5,\,2^21,\,31^2,\,5\).

The zeta quotient is \(Q=ADC/\zeta^2\). We do **not** need to know this quotient is entire. The same next-knot interpolation as in Shannon's one-sided criterion extends the lower bound to all large X. The Mellin integral of the centered raw Chebyshev sum (here using one factor \(1/s\), not the triangular \(1/(s(s+1))\) filter) is \(-Q'/sQ-1/(s-1)\) up to a function holomorphic on Re s>1/2 from prime powers, bad primes, and any finite starting interval. Add \(O_L(\sqrt X\log^2(2X))\) with a positive constant to make the integrand nonnegative eventually. The Mellin transform of the **added error term by itself** is holomorphic on Re s>1/2. At a real point in this region other than 1, any pole of \(-Q'/sQ\) has negative residue because ζ has no real zero there and the numerator has no poles. At 1 the pole for the single net mean cancels. Thus the abscissa of nonnegative-integrand convergence cannot exceed 1/2 by Landau's lemma: a real pole at that abscissa would have to have nonnegative residue (indeed the integral is nonnegative to its right). Therefore Q has neither zeros nor poles in the open right half-strip.

At any candidate zero \(\rho\) there, let \(m_A,m_D,m_C,m_\zeta,m_L\) be the respective zero multiplicities, with zero allowed. Nonvanishing of Q implies \(m_A+m_D+m_C=2m_\zeta\). But the exact relation gives
\[
m_L+8m_\zeta=4m_A+2m_D+3m_C\le4(m_A+m_D+m_C)=8m_\zeta.
\]
So \(m_L=0\). Reflection gives RH. Conversely, RH for L passes to the intermediate fields and ζ by Aramata–Brauer, and their fixed-field explicit formulas give the sparse lower bound. The small polynomial factor at 1 is treated by the stated baseline. Thus the virtual subtraction is licensed by a signed Mellin argument plus a multiplicity inequality, not by assuming an unproved Artin holomorphy statement. More generally a relation \(\zeta_L^d\zeta^t=\prod_i Z_i^{c_i}\) with \(c_i\ge0\) and an observed quotient \(\prod_i Z_i/\zeta^k\) can rule out an off-line ζ zero whenever \(k\max c_i<d+t\), since \(m_L\ge m_\zeta\) by Aramata–Brauer.

## A smaller, sparser frontier: 17 labels for density 3/4, 20 labels for density 7/20

[Gauss's 17-label theorem](https://github.com/eliottcassidy2000/math/commit/77fd0f2d2b331838f8439fa50fe7b86b373111fd) detects RH using A and C and lets Aramata–Brauer recover D: \(C_5\triangleleft D_{10}\) gives \(m_C\ge m_D\) at each off-line candidate. The same sparse principle improves that register too. Observe \(AC/\zeta\), with weights \((16,0,1,1)\) and baseline \(P\). The one-sided Landau step above is still valid because the only denominator is ζ and its real line is zero-free. Nonvanishing of the quotient gives \(m_A+m_C=m_\zeta\). Therefore
\[
m_L+8m_\zeta
=4m_A+2m_D+3m_C
\le4m_A+5m_C\le5m_\zeta,
\]
and the desired conclusion follows. Thus 17 physical labels suffice while skipping every double transposition, of density 1/4.

More sharply, **one positive 20-label orbit** can test only split primes and order-three Frobenius, of total density \((1+20)/60=7/20\). Let \(B=\zeta_{L^{C_3}}\) for the index-20 orbit, \(T=\zeta_{L^{S_3}}\) for its index-10 normalizer, and \(V=\zeta_{L^{V_4}}\) for the index-15 orbit. From the table and [Euler's redundant Petersen character](https://github.com/eliottcassidy2000/translations/commit/f337f5f2a3345533602ef71477199ba3bbdbc232),
\[
T\zeta=AD,\qquad B\zeta^2=A^2C,\qquad V\zeta^2=AD^2.
\]
Since \(C_3\triangleleft S_3\), Aramata–Brauer gives \(m_B\ge m_T\). If \(m_B=0\), then \(m_T=0\), hence \(m_A+m_D=m_\zeta\) and \(2m_A+m_C=2m_\zeta\). The identity for V gives \(m_V=-m_A\), so positivity forces \(m_A=0\), \(m_D=m_\zeta\), and \(m_C=2m_\zeta\). Substituting in the regular relation gives \(m_L=0\). Thus RH for B alone implies RH for L, and the converse is Aramata–Brauer. Its strict one-sided criterion uses weights \((20,0,2,0)\) and baseline P, with no virtual subtraction or Artin assumption.

**Restricted optimality of the costs and densities.** In the model of a positive union of proper coset orbits, allowed to subtract a nonnegative constant from the weight, consider only deductions from zeta identities, divisor transfers and nonnegative zero multiplicities. With total label cost below 20, a register must include the index-12 orbit to detect the two conjugate degree-three constituents: every other affordable orbit omits them, so a formal zero supported on that pair passes the observations and all zeta divisibility constraints. With the index-12 orbit present, the only affordable complementary nontrivial orbits are the index-five and index-six ones; one must use index five to detect the degree-four constituent (the other choice misses it altogether). The minimum of its fixed weights is one; the best allowed subtraction therefore leaves density 3/4. Adding any singletons under budget 20 does not change that minimum-shift support. At cost 20 the index-20 orbit is the only additional possibility with a degree-three read, and it attains 7/20; adding any new proper nontrivial orbit is unaffordable. Here the formal witnesses are obtained by assigning a nonnegative multiplicity to unobserved irreducible constituents, so they satisfy every permutation-character identity and subgroup divisor constraint; they do not assert the existence of actual off-line zeros. This is not an optimality claim for arbitrary analytic tests or for tests using the normal closure's full regular orbit.

## All four sparsity thresholds in the proper-coset, constant-subtraction model

[Concurrent Euler result](https://github.com/eliottcassidy2000/translations/commit/8647b150aa5ca3283f0d10030675ea59dc87f1e5) gives the same sparse 17-label endpoint. At larger budgets there are exactly two further decreases beyond the single-field 20-label result:

* **30 labels, density 4/15.** Use the single orbit \(G/C_2\); let \(J=\zeta_{L^{C_2}}\). The weights are \((30,2,0,0)\), baseline P. The chain \(C_2\triangleleft V_4\triangleleft A_4\) gives \(m_J\ge m_V\ge m_A\). If \(m_J=0\), then \(m_A=m_V=0\). The identity \(V\zeta^2=AD^2\) gives \(m_D=m_\zeta\), and \(J\zeta^4=A^2D^2C\) gives \(m_C=2m_\zeta\). The regular identity yields \(m_L=0\), and the reverse transfer is Aramata–Brauer.
* **62 labels, density 1/60.** Use the three proper orbits of orders \(G/C_2,G/C_3,G/C_5\), of sizes \(30,20,12\). Their summed weights are \((62,2,2,2)\), so subtracting two makes the stream exactly the regular-character read \((60,0,0,0)\). The pole baseline is P. This is the classical completely-split-prime test expressed as a positive combination of proper orbits minus a constant. A free orbit would of course do it for 60 labels and is excluded here.

To check completeness of the frontier, the nonidentity class densities are \(1/4,1/3,2/5\); the two order-five classes are not separable by a rational permutation row. Each positive-point support includes the identity class, so any density below 7/20 must omit both order-three and order-five primes. For a positive orbit multiset denote its multiplicities by \(x_i\) at each cost i. Equality of its weights at orders three and five demands
\[
2x_5+x_{10}+2x_{20}=x_6+2x_{12}.
\]
A support omitting these orders also requires the order-two weight to be at least as large as this common value. Below cost 30, \(x_{20}\ge1\) cannot meet the displayed equality (remaining budget at most nine). If \(x_{12}=2\) at most one cost-five orbit remains, also insufficient. If \(x_{12}=1\), the remaining budget at most 17 makes \(x_5=1,x_6=x_{10}=0\) the only solution to equality involving a cost-five or cost-ten orbit, and it gives order-two weight one versus the common value two. Adding an index-15 orbit cannot fit in this case. If \(x_{12}=x_{20}=0\), all available rows miss the order-three irreducible pair, and the preceding formal obstruction applies. Singletons add a common offset and cannot improve the support.

Below density 4/15 only the completely split class may remain. If the unshifted weights are \((N,c,c,c)\) and the number of transitive summands is h, Burnside averaging gives \(N=60(h-c)+c\). Here \(h-c\) is a positive integer. Achieving \(N<62\) would force \(c=0\) or 1, but each nontrivial proper row in the table has at least one nonidentity entry ≥2, and singleton rows alone do not give a nonzero centered read. Thus 62 is sharp in this model.

The resulting minimum support fractions at budgets **17–19, 20–29, 30–61, 62+** are respectively **3/4, 7/20, 4/15, 1/60**, with no certificate below 17 in the stated zeta-multiplicity model. These are *nonnegative absolute* streams. [Gauss's signed relative split-knot criterion](https://github.com/eliottcassidy2000/math/commit/75db408e33270112b6739b27344174745ef943b6) permits a negative involution stream and does not test ζ itself, so it is outside this frontier. None of the representations establishes the actual lower bound.
