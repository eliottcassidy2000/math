# The 2,3,6,18,36 ledger: critical splittings, smooth dimensions, and exact surface covers

This builds on the [56/61 simplex and Moore ledger](https://github.com/eliottcassidy2000/math/commit/2515ad006407a5ba7e24adf763148053af28c7b3). Keep three readouts separate: the rank of a simplex-number sequence, the order of a cone point in a surface, and the dimension of a smooth homotopy sphere. The given smooth Poincaré positive list is \(1,2,3,5,6,12,56,61\); [Wang–Xu](https://annals.math.princeton.edu/2017/186-2/p03) and [Behrens–Hill–Hopkins–Mahowald](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12301) are the relevant topology. We use it as the comparison list, not as a classification of all remaining even dimensions or a claim about 4.

## Two exact splits of the critical 6

The reciprocal budget of \((2,3,6)\) is 1. There are two useful ways to replace the 6 while preserving this budget:
\[
 1/6=1/12+1/12=1/12+1/18+1/36.
\]
The second split is the original \((2,3,6)\) rule applied inside the 6-slot itself, i.e. \(6\mapsto(2\cdot6,3\cdot6,6\cdot6)\). Thus the exact **critical replacement** is \((2,3,12,18,36)\). The earlier \((2,3,6,18,36)\) keeps the old 6 while adding two of its children, so it has **surplus \(1/12\)** instead. This explains the role of the smooth-positive 12 without having to pretend that 18 and 36 are smooth-positive dimensions.

Within the supplied smooth list the only reciprocal replacement of 6 using strictly greater ranks, with multiplicities allowed, is **two 12s**. Indeed if \(u/12+v/56+w/61=1/6\), multiply by 10248 and reduce mod 61. This forces \(61\mid w\), and \(w\le10\), so \(w=0\). The remainder is \(14u+3v=28\), giving \(u=2,v=0\). Requiring distinct ranks gives no replacement at all.

The tied shelf 56 is exactly \(S_{18}(2)+S_{36}(2)=19+37\), with \(S_d(j)=\binom{j+d-1}{d}\) for \(j\ge1\) and \(S_d(0)=0\). The first gap 61 of \((2,3,6)\) is repaired by both splits, but in different ways:
* \((2,3,12,18,36)\): \(61=3+1+1+19+37\);
* \((2,3,12,12)\): \(61=55+4+1+1\).

The replay finds that the all-smooth-rank critical list \((2,3,12,12)\) eventually misses, first at **10343**. The mixed critical \((2,3,12,18,36)\) has no gap through 200000 in the finite census. This is not a universality proof. In fact all these ledgers already cover every congruence using just ranks 2 and 3: at 2 triangular numbers alone are surjective since \(8x+1\) is a square in \(\mathbb Z_2\); at 3 use the smooth branch of the tetrahedral polynomial; at the other odd primes combine the image of the quadratic triangular polynomial (size \((p+1)/2\)) with the depressed tetrahedral cubic (size \(>p/2\) by the [collision-conic proof](../petersen_pollock_chanpak_20261208/POLLOCK-PORTS.md)), and lift the cubic's simple coordinate. Congruence coverage therefore cannot decide the different global behavior of the two critical replacements.

## Turn that same ledger into a topological experiment

Regard a list \(r_1,\ldots,r_m\) as cone orders on a sphere. Its orbifold Euler characteristic is \(2-m+\sum_i1/r_i\). For a degree \(D\) cover by an ordinary closed oriented surface, \(D\) is divisible by every order and \(\chi(\Sigma)=D\chi_{\rm orb}\) is even. Both conditions are elementary consequences of ramification: at each cone every point upstairs has local degree \(r_i\), with \(D/r_i\) such points. A surjective monodromy to a group of order \(D\), with product one and exact generator orders \(r_i\), constructs a regular example by taking the regular cover of the punctured sphere and filling its cyclic ends.

| Cone ledger | \(\chi_{\rm orb}\) | Minimum surface-cover degree | Genus at minimum |
|---|---:|---:|---:|
| \((2,3,6)\) | \(0\) | 6 | 1 |
| \((2,3,12,12)\) | \(-1\) | 12 | 7 |
| \((2,3,12,18,36)\) | \(-2\) | 36 | 37 |
| \((2,3,6,18,36)\) | \(-23/12\) | 72 | 70 |

Here are explicit minimal covers:
- Use \((3,2,1)\) in \(C_6\), \((6,4,1,1)\) in \(C_{12}\), and \((18,12,3,2,1)\) in \(C_{36}\) for the first three rows. Each tuple sums to zero, generates its group, and has the specified orders.
- In the last row, divisibility gives \(D=36k\), and \(D\chi_{\rm orb}=-69k\) makes \(k\) even. In \(D_8\times C_9\), write \(r^4=s^2=1,\ srs=r^{-1}\) for the dihedral factor of order 8, and \(t\) for the 9-clock. Take
\[
 (s,1),\quad(1,t^3),\quad(sr^{-1},t^3),\quad(r^2,t),\quad(r^{-1},t^2).
\]
The first coordinates multiply to 1 and the \(t\) exponents sum to 9. Orders are \(2,3,6,18,36\). The square of the fourth entry generates \(C_9\); the fifth and first then supply \(r\) and \(s\). Thus the minimum degree 72 is actually attained.
- There is **no abelian regular cover of any degree** for the last ledger: project the image of the generators to the 2-primary subgroup. Only the order-36 generator has order 4 there, while the others are killed by doubling. The sum-zero relation is impossible after doubling. The actual successful cover must use more than commuting local clocks.

The reciprocal count is preserved when one cone is replaced by children, yet the surface changes from flat to hyperbolic because the number of cone points changes. Keeping the 6 instead of its critical replacement further forces a nonabelian chart and doubles the minimal covering degree from 36 to 72. This is a literal geometric explanation of why the two numerical ledgers behave differently under composition. The surfaces are **all two-dimensional**; no construction here proves a high-dimensional smoothing result, and neither 56 nor 61 classifies any of the covers.
