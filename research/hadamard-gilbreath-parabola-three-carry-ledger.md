# Three linked parabola carries: exact zero table and signed correlations

[Heraclitus's joint carry law](https://github.com/eliottcassidy2000/math/blob/5248f3ffa2351510a7a0f16708ca47337bad7b23/research/heraclitus-gilbreath-parabola-carry-collision-joint-law.md) already computes the left four-term carry and the wide carry. The missing right four-term carry is not another independent read: its value is forced by the two existing reads.

Take five reduced square residues \(X_i=[(t+id)^2]_q/q\) at \(i=0,\ldots,4\). Define the signed integers
\[
 A=X_0-3X_1+3X_2-X_3,\quad
 C=X_1-3X_2+3X_3-X_4,\quad
 B=X_0-2X_1+2X_3-X_4 .
\]
All three are integers by their vanishing on quadratics modulo \(q\), and **\(B=A+C\)** exactly, before taking limits. In particular any two zero conditions force the third.

As \(q\to\infty\) in the original chart, \((X_0,X_1,X_2)\) tends to uniform cube law. Both adjacent AP blocks have the same zero probability \(8/27\), because shifting the quadratic sequence acts by an integer unimodular map on its first three torus coordinates. The wide shape has zero probability \(5/12\), and \(A=B=0\) has probability \(13/108\) by the joint calculation just cited. Hence the exact limiting table, indexed by which signed carries vanish, is:

| Zero carries | Probability |
|---|---:|
| none | \(25/108\) |
| \(A\) only | \(19/108\) |
| \(C\) only | \(19/108\) |
| \(B\) only | \(32/108\) |
| all three | \(13/108\) |

The adjacent AP zero indicators therefore have **positive** covariance \(95/2916\), although each AP indicator has the earlier negative covariance \(-1/324\) with the wide indicator. In particular the probability of at least one of these three failures is \(83/108\), not the value from three independent Bernoulli reads.

## Signed carries have a different correlation

Any distinct pair of square residues in a fixed-length chart has independent limiting uniform coordinates. In the quadratic torus representation this is the image of Haar measure under a rank-two integer matrix, hence uniform on the two-torus. Thus the centered representative \(X_i-1/2\) has variance \(1/12\), and every off-diagonal representative covariance vanishes.

For \(A_i=X_i-3X_{i+1}+3X_{i+2}-X_{i+3}\) it follows exactly in the limit that
\[
 \operatorname{Cov}(A_i,A_{i+h})=
 \begin{cases}
 (-1)^h\binom{6}{3-h}/12,&0\le h\le3,\\
 0,&h>3.
 \end{cases}
\]
The binomial is just the dot product of overlapping signed third-difference rows. Adjacent signed carry correlation is **−3/4**, opposite to the sign of the adjacent zero-indicator covariance. The wide carry's variance is \(5/6\), while each ordinary carry has variance \(5/3\). The exact sum of signed reads and the thresholded zero law are different pieces of information.

This is for the unfiltered parameter chart, not for a selected host, actual consecutive primes, or the Gilbreath leading wall.
