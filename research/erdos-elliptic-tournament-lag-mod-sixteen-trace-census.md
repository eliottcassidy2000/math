# A modulo-16 census for elliptic tournament lag traces

For Fermat's [lag-covariance curve](https://github.com/eliottcassidy2000/math/blob/0fa2e7d84a26491a3d8b926d532ff658737e7a53/research/fermat-elliptic-tournament-lag-correlation.md), let \(T(h)\) be the Frobenius trace over an odd finite field \(\mathbb F_q\) with \(q\equiv3\pmod4\). Write \(h\notin\{0,\pm1\}\), \(s=1/h\), and \(\chi\) for the quadratic character. Then \(T(h)\equiv q+1\pmod8\). In particular there are **no zero covariances after centering** when \(q\equiv3\pmod8\), not just no symmetry-forced zeros in the [signed dihedral analysis](https://github.com/eliottcassidy2000/math/blob/733a8572db7a538089d5da1e05b701627822bb33/research/gauss-elliptic-tournament-lag-dihedral-isogeny.md).

Modulo 16 the exact rule is
\[
 T(h)\equiv
 \begin{cases}
 q+1 & \chi(1+u)=1,\\
 q-7 & \chi(1+u)=-1,
 \end{cases}
 \qquad u=\text{the unique square among } \{s,-s\}.
\]
Among the \(q-3\) smooth lags, the first residue thus occurs \((q-3)/2-2\mathbf1_{q\equiv7\bmod8}\) times, and the second absorbs the remainder. For example at \(q=23\) they occur eight and twelve times. If \(q\equiv7\pmod8\), a zero trace must lie in the first class when \(q\equiv15\pmod{16}\), and in the second class when \(q\equiv7\pmod{16}\). The test constrains local traces, not BSD rank.

## Marked doubling on the lag curve

Translating the root at 1 to zero gives \(y^2=z(z+1)(z+s^2)\). It has full rational two-torsion. The halves of \((0,0)\) have \(z=s\) or \(-s\): substituting gives square values \(s^2(1+s)^2\) and \(s^2(1-s)^2\), respectively, and the doubling formula for \(z\) gives zero since its numerator is \((z^2-s^2)^2\). The other two nonzero two-torsion points cannot both be halved, since their coordinates are distinct and one of the two opposite differences is a nonsquare. In fact neither can be halved: if one were a double, adding the already divisible \((0,0)\) would make the other a double. The rational 2-primary part therefore has one cyclic factor of order 2 and one of order at least 4. In particular 8 divides the group order, and 16 divides it precisely if a half of \((0,0)\) itself has a rational half.

For a point \(P=(z,y)\) on a split cubic, the usual halving condition is that all three differences from the roots are squares. This is the split case of [the classical split-cubic halving criterion](https://people.math.ethz.ch/~halorenz/publications/pdf/div2.pdf#page=4), whose algebraic proof works over any field of odd characteristic. Necessity also follows from the tangent-line identity: at a root, the square of the tangent's value is \((z(Q)-e)^2(z(2Q)-e)\). Here only \(z=u\) can pass the first square test because \(\chi(-1)=-1\). At \(z=u\), the other two differences are \(1+u\) and \(u+u^2=u(1+u)\), so they are simultaneously squares. This gives the stated congruence for the trace.

Each eligible square \(u\notin\{0,\pm1\}\) gives two lags. To count those with \(1+u\) square, sum \((1+\chi(u))(1+\chi(1+u))/4\) over \(u\ne0,-1\) and remove \(u=1\) if \(\chi(2)=1\). The first two character sums cancel and the product sum is \(-1\) (complete the square, then count a difference of squares equal to a nonzero constant); thus the result before the removal is \((q-3)/4\). This proves the formula. Direct character sums checked all 3,264 smooth lags in prime fields \(q\le251\) with \(q\equiv3\bmod4\).
