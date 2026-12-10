# Two signed six-mask sectors have exact positive-deficit clocks

The [six signed ray ceilings](tournament_six_mask_signed_sectors_exact_support_determinants_20261210.md) determine the leading constants but not the exact realizable integers. For its coefficient codes \(4\) and \(41\), the signed optimum on actual regular tournaments of **every odd order** is:
\[
 \boxed{
 \begin{aligned}
 H_4(n)&=\frac{29n^2-29+8\,\mathbf1_{3\mid n}}{24},\\
 H_{41}(n)&=\frac{23n^2-23+8\,\mathbf1_{3\mid n}}{24}.
 \end{aligned}}
\]
The two correction clocks have least period three in the index of successive odd orders. Neither has any zero class there. The period is visible entirely in positive deficits, not the zero-indicator criterion.

## On the maximizing support

For code 4 use rays \(A=(0,1,3,7,15,31)\) in the usual last-bit numbering. For code 41 use rays \(A=(0,2,3,7,15,31)\). Both have a transitive preferred ray orientation in the order shown (check the sign of the determinant for each pair), so every odd integer population on the support attains its ray score by alternating antipodal excesses and near-regular internal completion.

Use \(M=2C=|r_i^{\mathsf T}Wr_j|/2\), so the population score is \(x^{\mathsf T}Mx/4\). On the two supports the respective matrices are
\[
 M_4=\begin{pmatrix}
0&3&6&7&8&5\\3&0&5&8&7&6\\6&5&0&5&6&7\\
7&8&5&0&3&6\\8&7&6&3&0&5\\5&6&7&6&5&0
\end{pmatrix},\qquad
 M_{41}=\begin{pmatrix}
0&3&4&5&6&5\\3&0&3&6&5&6\\4&3&0&5&6&5\\
5&6&5&0&3&4\\6&5&6&3&0&3\\5&6&5&4&3&0
\end{pmatrix}.
\]
Their row sums are 29 and 23, respectively. Write \(e_i=6x_i-n\) on the chosen support. The deficit is \(-e^{\mathsf T}Me/144\). For \(n\equiv1\bmod6\), increase any one rounded population by one; the error vector is a permutation of \((5,-1,-1,-1,-1,-1)\). Use its negative at \(n\equiv5\bmod6\). For \(n\equiv3\bmod6\), use \((-3,3,-3,3,-3,3)\). Substitution gives deficit numerators \(174,126,174\) for code 4 and \(138,90,138\) for code 41, as claimed.

For code 41 this is already the global upper bound \(\lfloor23n^2/24\rfloor\) at every odd \(n\), by the exact signed ray ceiling and the integer character of the readout.

## Excluding the one-integer improvement for code 4

For orders divisible by three, the constructed score is the global upper bound \(\lfloor29n^2/24\rfloor\). The other odd orders need a sharper certificate. With normalized populations, the exact support-determinant replay gives
\[
 \max_x\left\{\frac{x^{\mathsf T}Mx}{4}+\frac14\sum_{i\notin A}x_i\right\}
 =\frac{29}{24}.
\]
To reproduce this using the existing six-mask exact replay, use code 4, double its integer matrix \(M\), and use bonus flag \(b_i=1\) exactly outside \(A\). The replay then returns \(29/12\) for **twice** the penalized score; the maximum support is \(A\). This is a linear bonus, so the positive-definite support pruning and all adjugate updates are unchanged. In integer order \(n\), any occupied outside ray therefore costs at least \(n/4\). At odd \(n\ge5\) this already exceeds \(174/144\), so it cannot improve the constructed score. Order \(1\) is zero, and order \(3\) was covered by the floor argument.

On \(A\), \(-M_4\) dominates the identity on the sum-zero space. In the difference basis against index zero, the leading minors for the difference are \(4,31,208,561,2376\), all positive. If a candidate improves on the exhibited numerator \(E\) (174 or 126), then \(\sum e_i^2\le E\) and \(|e_i|^2\le 5E/6\) by the sum-zero condition. Thus a tiny integer enumeration suffices. At residues \(1,3,5\) its minima are exactly \(174,126,174\):

~~~python
from itertools import product
from math import isqrt

M = [[0,3,6,7,8,5],[3,0,5,8,7,6],[6,5,0,5,6,7],
     [7,8,5,0,3,6],[8,7,6,3,0,5],[5,6,7,6,5,0]]
for n,E in [(1,174),(3,126),(5,174)]:
    R = isqrt(5*E//6)
    vals=[j for j in range(-R,R+1) if (j+n)%6==0]
    b=E
    for v in product(vals,repeat=5):
        x=-sum(v)
        if x not in vals: continue
        e=(*v,x)
        b=min(b,-sum(M[i][j]*e[i]*e[j] for i in range(6) for j in range(6)))
    assert b==E
~~~

The two sectors have different leading signals and distinct loss sizes, yet the same phase offset at multiples of three. The proof gives exact tournament scores, not just constant-size corrections for a continuous ray relaxation.
