# Moving the origin of a square-sum graph

Let $G(a,n)$ have vertices $a+1,\ldots,a+n$, with distinct vertices joined when their ordinary sum is a square. The unshifted graph has a path at every order from 25 and a cycle at every order from 32. The earlier translated-triple argument fixes two edge roots by their difference of squares. Here the object being translated is the entire consecutive interval. [Gerbicz's own statement and construction link](https://oeis.org/A090461) · [Prior translated triples](../session82_decimal_aliquot_square_sum_20261028/SQUARE_SUM_TRANSLATIONS.md)

**PROVED.** For each fixed $n\ge3$, only finitely many nonnegative shifts $a$ admit a Hamiltonian path. Write $b=\lfloor(n-2)/2\rfloor-1$. A necessary condition is $b\ge2$ and
\[
                       2a+3\le b^2 .
\]
Indeed a square sum $s$ gives the partial reflection $v\mapsto s-v$. One available reflection gives a matching. With two available square sums $s<t$, every vertex reached from $v$ has residue $v$ or $s-v$ modulo $t-s$. Here $t-s\ge3$, and three consecutive vertices occupy three different residues. Consequently a connected interval of length at least three needs at least three square levels. All levels lie between $2a+3$ and $2a+2n-1$. If the smallest root is $r$, the three levels span at least $(r+2)^2-r^2=4r+4$. It follows that $r\le b$. This gives a termination bound for searching **all** shifts.

More generally let $g$ be the gcd of all level differences, provided there are at least two. Each component meets at most two residues modulo $g$. Connectivity for $n\ge3$ forces $g=1$. Indeed $g\ge3$ is impossible and if $g=2$ then the squares have one parity. All even squares are divisible by four and all odd squares are one modulo eight, contradicting $g=2$.

**FINITE-EXACT.** These are all admissible nonnegative shifts in the indicated orders. Every branch of the vertex-simple path search either extends along a true square edge or is pruned by an endpoint degree condition. A cycle may start at any one fixed vertex. A path with a graph leaf may start at that leaf. In a partial path with fixed current end, at most one unused vertex can have residual degree at most one.

| Interval length | Shifts with a path | Shifts with a cycle |
|---:|---|---|
| 15 | 0 | none |
| 21 | none | none |
| 23 | 0, 6 | none |
| 24 | 2, 5, 6 | none |
| 25 | 0, 5, 6 | none |
| 31 | 0, 1, 2, 3, 4, 16 | 3 |
| 32 | 0, 1, 2, 3, 10, 15, 16 | 0 |

For example, the interval from 4 to 34 closes into the following cycle of length 31. The last and first entries sum to 25.

    8 28 21 15 34 30 19 6 10 26 23 13 12 24 25 11 14 22 27 9 16 33 31 18 7 29 20 5 4 32 17

**A second meaning of changing origin.** Put $\phi_a(x)=x+a$ on the nonnegative integers. Transporting both operations gives $u\oplus_a v=u+v-a$ and $u\otimes_a v=(u-a)(v-a)+a$. In that arithmetic the predicate “sum is a square” is carried exactly by $\phi_a$. Likewise a reduced FRACTRAN branch $x\mapsto px/q$ becomes $u\mapsto a+p(u-a)/q$, guarded by $q\mid u-a$. This conjugates the full priority program. The finite shift spectrum above results from retaining ordinary integer addition and squaring on the translated labels. In the tournament construction an ordinal suffix shifts actual degrees while preserving Hamiltonian counts, giving another explicit transport law. [FRACTRAN registers](REGISTERS.md) · [Ordinal score transport](SWITCHES.md)

Run the [exact search](shifted_windows.py) with Python 3. The terminal shift is proved for all $n$. The table classifies the seven displayed values of $n$.
