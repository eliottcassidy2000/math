# What the 32 inverse-pair signatures remember

For the kernel of order eleven, five steps of squaring take every root to its inverse, since \(2^5\equiv-1\pmod{11}\). The first field defining the individual nonidentity roots is \(\mathbf F_{1024}\). The five unordered pairs are already individually defined over \(\mathbf F_{32}\). We use the trace that forgets the sign in each pair to calculate elliptic ranks, heights, and ordinary tournament path counts. The sign labels, the abscissas on a curve, and the rational points of its Jacobian each carry different information.

## Five circuit bits and ten tournament edges

The [previous quintic construction](../quintic_pollock_29_20261129/README.md) assigns square-sum root parities to the five inverse pairs. All 32 signatures occur on simple circuits by order 29. The unique order-32 spanning necklace has signature zero. The zero and all-ones signatures give the same six-site tournament path count, 15. Restoring the two root labels above each pair distinguishes them in two ways.

| Signature | Heights of the 32 explicit sections above it | Path counts of the 32 labeled five-site tournaments above it |
|---|---|---|
| Zero | 0, 10, 18, 24, 28, 30 | 1, 3, 5, 15 |
| All ones | All 32 have height 30 | 9, 11, 13, 15 |

**PROVED.** For a signature of weight \(w\), the sections have exactly \(6-w\) distinct heights and the tournaments average exactly \((15+6w)/4\) Hamiltonian paths. To orient the tournament, mark at each vertex of the regular pentagon its two outgoing arcs. A bit is one exactly when one reversal in that pair makes the wedge traversable through its center. The mean only depends on the weight because no two marked wedges can occur in the same Hamiltonian order. At every regular order \(n\equiv1\pmod4\) starting at nine, every complete outgoing pairing admits disjoint wedges and the average has nonzero quadratic terms. In every order the surviving coefficients are indexed by unions of wedges forming a linear forest. [General formula and five-site distributions](WEDGES.md)

Every one of the 80 upward signature switches can be lifted to a physical five-site reversal gaining exactly two paths, with a choice of starting count from \(\{3,11\}\). There are exactly 120 squares for which the four choices fit together, and no compatible three-dimensional face. Ten additions of a single root label simultaneously raise the five-site count, the six-site count, and the elliptic height by two. [Exact flips, squares and obstruction](WEDGES.md)

On six sites, a physical arc flip sends 41 Hamiltonian paths to 43 while adding one generator of the elliptic section lattice changes height 28 to 30. There are 80 such simultaneous increases in the marked ten-bit cube. This gives a finite selector for an exact gain. The absolute midpoint at the exponent-61 perfect number remains open. [Height distribution, quadratic form and one-arc witness](MASKS.md)

## What genus and rank measure here

An elliptic equation in two coordinates defines a curve of dimension one. Its genus is one. A hyperelliptic double cover can still have two coordinates and much larger genus. For \(y^2+y=x^{11}\) the genus is five, the Jacobian has dimension five, and the first homology of the complex curve has rank ten. Its Mordell–Weil rank depends on the base field and on which group is being measured.

| Group | First field | Intermediate field | Full root field |
|---|---:|---:|---:|
| Jacobian rank of the hyperelliptic companion \(w^{11}=T(1-T)\) | 0 over \(\mathbf Q\) | 0 over the real quintic | 0 over \(\mathbf Q(\zeta_{11})\) |
| Jacobian rank of the actual monomial unit-gap curve \(w^{11}=T(1-T)^2\) | 1 over \(\mathbf Q\) | 5 over the real quintic | 10 over \(\mathbf Q(\zeta_{11})\) |
| Section rank of \(Y^2+Y=X^3+t^{11}\) | 2 over \(\mathbf F_2(t)\) | 10 over \(\mathbf F_{32}(t)\) | 20 over \(\mathbf F_{1024}(t)\) |

The smooth curve in the second row is nonhyperelliptic of genus five. The two genus-five curves have the same zeta function at two. Their distinct rational ranks are published inputs. On the unit-gap curve the rotations of one explicit non-torsion divisor give all ten rational directions over the cyclotomic field. When reduced modulo two these generators produce \(C_{11}\times(C_3)^{10}\); their five sums over inverse pairs produce \(C_{11}\times(C_3)^5\). [Cyclotomic descent and reduction certificate](GAP.md) · [Gross–Rohrlich](https://doi.org/10.1007/BF01403161)

In the third row a single explicit rational section and an endomorphism squaring to \(-2\) give two independent directions for every orbit of the roots. The exact rank over \(\mathbf F_{2^m}(t)\) is \(2\gcd(10,m)\). Changing the constant elliptic curve to the reduction of the modular curve \(X_1(11)\) gives rank zero over both displayed extension fields. The choice of elliptic curve controls which Frobenius eigenvalues match. On the genus-five Jacobian itself, the ten lifts of the five kernel abscissas instead generate a finite subgroup \((C_{33})^5\). [Explicit sections, lattice index and twist](SECTIONS.md) · [Finite Jacobian groups and point certificates](HYPER.md)

## The additive gap, the crossing, and the earlier 1,024

The corrected unit differences are \((2+7)-(3+5)=1\) and \(2\cdot7-3\cdot5=-1\). The sums are \(3^2\) and \(2^3\). These are the unique four distinct primes with these **opposite signed unit gaps**. Translating all four primes by one gives the equal product \(3\cdot8=4\cdot6=24\). The translated problem has an elliptic quotient of rank one, and three genus-two double covers with that same quotient have Jacobian ranks 1, 2 and 3. The [earlier decimal 1,024 calculation](../decimal_1024_extensions_20261116/README.md) independently uses the *same smaller pair*: \(3+5=8\) and \(3\cdot5+1=16\) give \(1024+1=(3\cdot8+1)(5\cdot8+1)=25\cdot41\). [Prime uniqueness, translations, rank proofs and the quadratic branch field](ADDITIVE.md)

The opposing gaps also dictate the change in torus-knot genus, since \(2g(p,q)=pq-p-q+1\). A braid calculation gives a single crossing change from \(T(3,5)\) to \(T(2,7)\). The determinant of the *two slopes together*, with the indicated coordinate ordering, is eleven. The associated knot \(T(2,11)\) has a genus-five fiber with 1,024 binary homology classes; reversal of the eleven branch labels realizes the same trace onto 32 signatures. The section height modulo four recovers its quadratic intersection refinement. [Braid certificate, branch labels, rational-point calculation and torsion packets](KNOTS.md) · [Feller's adjacency theorem](https://doi.org/10.2140/agt.2014.14.769)

Each certificate is a standalone Python script beside its proof. Run it with Python 3.10 or newer. To reproduce the search that found the section, run `python3 sections.py --search` from this directory.
