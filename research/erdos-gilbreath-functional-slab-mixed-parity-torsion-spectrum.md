# Mixed-parity functional slab torsion: exact spectrum at fixed odd-basin parity

**PROVED (finite inventory support).** For the loopless partial functional crown slabs in [Gauss's Smith law](https://github.com/eliottcassidy2000/math/blob/f66c981a8948288ba4b3d018e1e0fe088173f6b9/research/gauss-gilbreath-crown-functional-slab-smith-law.md), fix \(m\ge3\), odd \(K\ge3\), \(E\) even cycles, \(O\ge1\) odd cycles, and \(u\) odd-cycle basins whose *whole size* is even. This extends the [even-only spectrum](https://github.com/eliottcassidy2000/math/blob/97d2d0b2ccace00ad4cb5354b6aacb37a7344595/research/littlewood-gilbreath-functional-slab-even-spectrum.md). Set
\[
 s=m-2E-3O-u,\qquad M=mK(K+1)-2K^2-2E-3O-u.
\]
These parameters are feasible exactly when \(0\le u\le O\) and \(s\ge0\). The rank is \(mK-E\). For fixed \(u\), the full list of allowable values of Gauss's parameter \(g\) is the union of:

* \(M-2j\), for \(0\le j\le\max(0,s-1)\);
* if \(E\ge1\), each \(d\) with \(1\le d\le s\) for which \(2j\equiv M\pmod d\) has a solution in \(0\le j\le\max(0,s-d-1)\).

The torsion groups for these values are \((\mathbb Z/2)^{O-1}\times\mathbb Z/g\) when \(O-u\le1\), and \((\mathbb Z/2)^{O-2}\times\mathbb Z/(2g)\) otherwise. To remove the parity constraint, take the union over all feasible \(u\). The small-order test adds a genuine parity wall: if \(M\) is odd, no small even \(d\) can occur. In all other cases the test is one least nonnegative residue after dividing the congruence by \(\gcd(2,d)\).

## Proof

Each even basin has size \(2+\alpha_i+2b_i\), where \(\alpha_i\ge0\) is its bipartition imbalance after choosing the larger side positive and \(b_i\ge0\). Odd basins have total size \(3O+u+2p\) for some \(p\ge0\), by the prescribed parity. Let \(z\) be the number of colors in the sink components and \(l\) their total number of odd-depth vertices. Then \(l\le\max(0,z-1)\). Write
\[
 A=\sum_i\alpha_i,\qquad b_0=p+\sum_i b_i,\qquad j=b_0+l.
\]
The exact color budget is \(A+2b_0+z=s\). In particular \(j\le\max(0,s-A-1)\): for \(z=0\) use \(j\le\lfloor(s-A)/2\rfloor\), and for \(z>0\) use \(j\le b_0+z-1\). Gauss's terminal gcd is therefore \(\gcd(M-2j,\alpha_1,\ldots,\alpha_E)\).

For \(A=0\) these are precisely the first branch. For \(A>0\), \(g=d\) divides each imbalance, so \(A\ge d\), giving the necessary window and congruence. Conversely start with bare transpositions and triangles, attach one leaf to each of \(u\) triangles to mark the required parity, and leave other colors free. To realize the small branch attach \(d\) leaves to the same vertex of one transposition; its imbalance is \(d\), with no change to \(b_0\). To realize the first branch use no such leaves. In either branch a positive desired \(j\) costs \(j+1\) colors for a fresh sink with \(j\) inward leaves; \(j=0\) costs nothing. The stated window is exactly what makes this construction possible. Leave all remaining colors unedited. This proves necessity and sufficiency without requiring bare cycles or uniformly sized basins.

## Finite checks and a separating example

Enumerating every loopless partial map for \(3\le m\le7\) and \(K=3,5,9\) reproduces the formula in all 54 feasible \((m,K,E,O,u)\) cases with at least one odd cycle. For a larger example, use \(m=13,K=9,E=1,O=2\), so rank is always 116. The three parity choices give:

| \(u\) | large \(g\) values | small \(g\) values | group |
|---|---|---|---|
| 0 | 992, 994, 996, 998, 1000 | 1, 2, 4, 5 | \(\mathbb Z/(2g)\) |
| 1 | 993, 995, 997, 999 | 1, 3 | \(\mathbb Z/2\times\mathbb Z/g\) |
| 2 | 994, 996, 998 | 1, 2 | \(\mathbb Z/2\times\mathbb Z/g\) |

Thus, for example, cyclic order 10 and the Klein four group occur at this same rank, but in different marked-parity classes. The two-color seam obstruction is the coefficient 2 in the shared terminal equation, not an obstruction to unrestricted unread triples or a claim about prime-tape realizability. Gilbreath remains open.
