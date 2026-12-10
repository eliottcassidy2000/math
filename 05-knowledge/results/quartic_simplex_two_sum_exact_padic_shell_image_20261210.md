# Exact two-sum shells on the quartic simplex rail

December 10, 2026. [The two-character quartic criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796888442936519) decides whether two or three summands are needed in dimension \(5p^a-1\). The stronger readout is the **entire two-sum image**: a failing character either removes a whole residue class or leaves precisely its even-valuation shells around a shifted critical value.

Fix \(p\ge7\), \(a\ge0\), \(P=p^a\), and multiply the binomial values by \(384\), a \(p\)-adic unit. On the occupied branch put
\[
G(u)=384\binom{P(u+5)/2-1}{5P-1},\qquad
F(u)=(u^2-1)(u^2-9).
\]
The occupied-branch expansion gives \(G\equiv F\pmod{p^2}\) coefficientwise. Also \(G(-u)=G(u)\) exactly: the even-degree falling-factorial polynomial is invariant under \(X\mapsto(5P-2)-X\). For \(a=0\), \(G=F\). For \(a>0\), any nonoccupied branch contributes zero mod \(p\).

Let \(C_0=G(0)\). If \(5\) is a square in \(\mathbb F_p\), let \(t\in\mathbb Z_p\) lift either square root of five with \(G'(t)=0\), and set \(C_1=G(t)=G(-t)\). Such roots exist uniquely in their residue discs by \(F''(\pm\sqrt5)=40\) mod \(p\). Write
\[
\mathcal E_p=\{0\}\ \cup\ \{\delta\in\mathbb Z_p:v_p(\delta)\text{ is even and at least }2\}.
\]

## Exact image inside each exceptional residue class

- If \(-1\) is a nonsquare, the class \(B=-32\bmod p\) is **empty** if \(5\) is a nonsquare, and otherwise the attained part of that class is \(2C_1+\mathcal E_p\).
- If \(2\) is a nonsquare, the class \(B=-7\bmod p\) is **empty** if \(5\) is a nonsquare, and otherwise the attained part is \(C_0+C_1+\mathcal E_p\).
- At \(p=7\) there is the extra class \(B=4\bmod7\), with attained part \(2C_0+\mathcal E_7\). At \(p=13\) the extra class \(B=4\bmod13\) is empty.
- Every other class is entirely attained.

This describes sums of two values on the **full** original input space, after multiplication by \(384\). In particular each shell class keeps exactly \(1/(p+1)\) of its own Haar measure. A fully missing class and a shell class have different obstructions even though both require a third slot.

## Why the shell persists at all depths

In the \(-32\) fibre, anisotropy of \(U^2+V^2\) forces \(u^2=v^2=5\) mod \(p\). In the \(-7\) fibre the conic identity \((u^2+v^2-5)^2=2u^2v^2\) forces one input to be zero and the other to square to five. Neither deficient target can occur with an inactive slot: the corresponding single equation requires a square root of \(-1\) or of \(2\), respectively, and the deficient targets themselves are nonzero. The finite checks below include the same single-slot exclusion for the two extra classes.

Inside a critical disc \(u=t_0+pz\), Taylor expansion gives
\[
G(t_0+pz)=G(t_0)+p^2 z^2 A(z),\qquad A(z)\equiv\lambda\pmod p
\]
coefficientwise, with \(\lambda\) a unit (choose the exact constant \(A(0)\)). The map \(z\mapsto z\sqrt{A(z)/\lambda}\) is a bijective \(p\)-adic analytic reparameterization: take the square root congruent to one, then the resulting map is \(z\) modulo \(p\) with unit derivative and unique lifts on every residue disc. Thus the chart image is exactly \(G(t_0)+p^2\lambda\{z^2:z\in\mathbb Z_p\}\). At the zero critical point the unit coefficient reduces to \(-10\); at the other two it reduces to \(20\). Equal critical types give a binary form with nonsquare test \(-1\); mixing the two types gives test \(2=-20/(-10)\). Whenever the test fails, the form is a unit multiple of the norm from the unramified quadratic extension. Its nonzero integral values have exactly the even valuations and include all units at each such valuation, by the finite-field norm and Hensel lifting. The prefactor \(p^2\) gives precisely \(\mathcal E_p\).

## The regular residues and the small replay

For \(p\ge43\), the [quartic fibre theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796888442936519) gives a regular pair in every fibre apart from the character-deficient ones, so Hensel fills those classes. For \(7\le p\le41\), the following ranges are from an exact two-input residue replay. A class with a regular pair is again full.

| \(p\) | No regular occupied pair | No occupied pair at all |
|---|---|---|
| 7 | 3, 4 | 3 |
| 11 | 1, 4 | none |
| 13 | 4, 6 | 4, 6 |
| 17 | none | none |
| 19 | 6, 12 | none |
| 23 | 14 | 14 |
| 29 | 22 | none |
| 31 | 30 | none |
| 37 | 30 | 30 |
| 41 | none | none |

Reproduce by listing \(F(u)+F(v)\bmod p\) for \(0\le u,v<p\) and marking a pair regular if \(4u(u^2-5)\) or \(4v(v^2-5)\) is nonzero. All listed deficient residues are nonzero; none is an occupied single value, since adding the regular zero \(F(1)=0\) would have produced a regular pair. The additional class \(4\bmod7\) has just the zero-zero critical type, yielding the stated shell.

Finally \(\mu(\mathcal E_p)=(1-1/p)\sum_{j\ge1}p^{-2j}=1/[p(p+1)]\), while a whole residue class has measure \(1/p\). The local target keeps a precise fraction, not merely a pass/fail bit.
