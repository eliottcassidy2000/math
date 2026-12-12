# Paley quartet types from elliptic 4-torsion and the trace alone

The [cross-ratio/pole dictionary](https://github.com/eliottcassidy2000/math/commit/77f266ece10faad6c041e69a273540e522c83f96) distinguishes the Legendre parameter and the twist. The entire *joint histogram* compresses a second time: for \(q\equiv3\pmod4\), conditional on the quartic Frobenius trace A, the cyclic-triangle count c of a uniform Paley quartet has the exact distribution
\[
\begin{array}{c|ccc}
 & c=0&c=1&c=2\\ \hline
q+1-A\equiv4\pmod8 & 0&1&0\\
q+1-A\equiv0\pmod8 &
  (q-7-A)/(2(q-3-A))&0&(q+1-A)/(2(q-3-A))
\end{array}
\]
for every trace with positive probability (\(q\ge7\)). In particular **the quartet has exactly one cyclic triangle iff its elliptic curve has no rational point of order four**, or equivalently has exactly two powers of 2 in its group order. The trace histogram alone determines the two-coordinate switch deck distribution, although the trace does not identify the individual c=0 versus c=2 cards. This is a statement about the Paley deck, not other doubly regular tournaments.

## Eight sign patterns replace a pole enumeration

Fix a Legendre parameter \(\lambda\ne0,1\) and pole h avoiding \(0,1,\lambda\). Let \(a=a_\lambda\) be the Legendre trace, \(\alpha=\chi(\lambda)\), \(\beta=\chi(\lambda-1)\), and let \(x,y,z\) be the three signs of \(0-h,1-h,\lambda-h\). Then the twist sign is \(\tau=-xyz\) and \(A=\tau a\). In the ordered quartet \((\infty,0,1,\lambda)\) pushed through \(u\mapsto1/(u-h)\), the outward spokes from \(\infty\) have signs \(x,y,z\); an edge from finite i to finite j has sign \(-\chi(j-i)s_i s_j\).

For each choice \(x,y,z\in\{\pm1\}\), its number of poles is \(1/8\) times
\[
q-3+(1+\alpha)x+(\beta-1)y-(\alpha+\beta)z
 -(1+\alpha\beta)xy+(\beta-1)xz-(1+\alpha)yz+a xyz.
\]
This is the Fourier expansion of the three sign indicators. Single-character sums lose just the other two roots; each two-character sum is -1 on the full field and loses the third root's sign product; the triple sum is \(a_\lambda\), since these signs are taken on \(i-h\), not \(h-i\).

Substituting the eight sign patterns in the directed triangle test, and summing their indicated multiplicities for each twist \(\tau\), gives:

| Legendre sign class | c=0 poles | c=1 poles | c=2 poles |
| --- | ---: | ---: | ---: |
| \((\alpha,\beta)=(-1,+1)\) | 0 | \((q-3-\tau a)/2\) | 0 |
| each of the other three sign classes | \((q-7-\tau a)/4\) | 0 | \((q+1-\tau a)/4\) |

For reproducibility, the triangle test in a triple \(i,j,k\) is simply \(e(i,j)=e(j,k)=e(k,i)\) for the signs defined above. The two entries in the last row differ by exactly two poles for each fixed twist and each fixed parameter.

## Why this split is the 4-torsion test

The Legendre curve has its full rational 2-torsion. By the [Bekker–Zarhin halving criterion](https://arxiv.org/abs/1702.02255), a root point \((u,0)\) is divisible by 2 exactly when the differences \(u-v\) to the other roots are both squares. The root 0 cannot be halved because \(\chi(-1)=-1\); the root 1 can be halved exactly when \(\beta=-1\); the root \(\lambda\) exactly when \(\alpha=\beta=+1\). Thus \((-1,+1)\) is the unique class without order four. A finite abelian group with exactly four elements killed by 2 and no element of order four has 2-primary order exactly four. The converse is immediate. The quadratic twist keeps the same mod-8 group order: \(a\equiv0\pmod4\) since \(q+1\equiv0\pmod4\) and full rational 2-torsion implies \(\#E\equiv0\pmod4\), so \(a\equiv-a\pmod8\). Both the conditional distribution and the pointwise c=1 test now follow from the table. In particular a Paley quartet of c=0 or c=2 necessarily has an elliptic curve with rational 4-torsion.

As a further simplification, \(\lambda\mapsto1-\lambda\) exchanges the Legendre traces \(a\) and \(-a\) (change the sign of the cubic by substituting \(u\mapsto1-u\)). The signed quartet trace distribution is therefore the exact tilt
\[
\Pr_{\rm quartet}(A=t)
=\frac{q-3-t}{q-3}\Pr_{\rm Legendre}(a=t).
\]
This recovers the even/odd moment identity and, with the conditional table, gives the full joint deck. The number of parameters in the order-four-free class is \((q+1)/4\), by expanding \((1-\chi(\lambda))(1+\chi(\lambda-1))/4\); hence the c=1 marginal is exactly \((q+1)/(4(q-2))\).

**Algorithmic consequence.** Once the list of Legendre traces is known, all pole summation disappears, even for the joint distribution. For prime q that list is obtained from one circular convolution: \(a_\lambda=\sum_u \chi(u(u-1))\,\chi(\lambda-u)\). For prime powers the same identity is a convolution on the additive field group. No independence of the two readings is assumed.
