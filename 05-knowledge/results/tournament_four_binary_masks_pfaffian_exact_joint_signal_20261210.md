# Four binary masks: the six joint signals are governed by a Pfaffian

December 10, 2026. Beyond [the three-mask cube theorem](tournament_three_binary_masks_cube_sharp_joint_bounds_20261210.md), let \(u_0,\ldots,u_3\) be binary masks on a regular tournament of odd order \(n\), with skew sign matrix \(K\). Put \(Z_{ij}=u_i^{\mathsf T}Ku_j\), \(i<j\). Then
\[
 \boxed{\max\sum_{i<j}|Z_{ij}|=\frac{5(n^2-1)}8
        =\left\lfloor\frac{5n^2}{8}\right\rfloor.}
\]
In fact for a fixed sign request \(W=(w_{ij})\), with \(w_{ij}=\pm1\) for \(i<j\) and \(W\) skew, the exact signed optimum is
\[
 \max\sum_{i<j} w_{ij}Z_{ij}
 =
 \begin{cases}
  5(n^2-1)/8,&|\operatorname{Pf}W|=1,\\
  3(n^2-1)/8,&|\operatorname{Pf}W|=3.
 \end{cases}
\]
The Pfaffian \(w_{01}w_{23}-w_{02}w_{13}+w_{03}w_{12}\) compares the three opposing pairs of tetrahedral edges. Taking absolute values after the six measurements uses the first sector.

## Antipodal rays and the two sign types

Center each mask by \(1/2\), unchanged in these bilinear readings because \(K\mathbf1=0\). A vertex now gives a sign vector \(r/2\); let \(r_0=+1\) in the representative of its antipodal ray. Label the resulting eight rays by the three-bit mask of plus signs among the remaining coordinates, from \(0\) to \(7\). If \(x_i\) is its population, the signed objective is at most
\[
 \Phi(x)=\sum_{i<j} C_{ij}x_i x_j,\qquad C_{ij}=\frac{|r_i^{\mathsf T}W r_j|}{4}.
\]
Indeed the antipodal signs can only negate the contribution across a pair of vertices, and contributes zero on a common ray.

Complementing an individual mask or permuting masks changes \(W\) by a signed permutation. After normalizing \(w_{0j}=-1\) for \(j>0\), the three remaining comparisons form either a transitive triple or a directed triangle. These are the two normal forms. The former has absolute Pfaffian \(1\) and can use all upper entries \(-1\); the latter has absolute Pfaffian \(3\) and can use all upper entries \(-1\) except \(w_{02}=1\).

## Pfaffian-one sector: all mass can be put on four rays

For the all-negative upper normal form the exact ray matrix is
\[
 C=\frac12\begin{pmatrix}
0&3&1&4&1&2&0&3\\
3&0&0&3&2&1&1&4\\
1&0&0&1&0&1&1&2\\
4&3&1&0&1&0&2&3\\
1&2&0&1&0&1&1&0\\
2&1&1&0&1&0&0&1\\
0&1&1&2&1&0&0&1\\
3&4&2&3&0&1&1&0
\end{pmatrix}.
\]
Rows \(2,4\) are bounded entrywise by the average of rows \(0,3\), row \(5\) by row \(3\), and row \(6\) by row \(0\). Move the population of each dominated ray to its indicated mixture. The new contributions to all other rays are no smaller, and additional within-mixture contributions are nonnegative, so this can only increase the continuous upper bound.

The surviving quartet \(0,1,3,7\) has internal weights \(2\) on pairs \(03,17\), and weight \(3/2\) on the four cross edges. For pair totals \(x,y\), the bound is
\[
 \frac{x^2+y^2}{2}+\frac32xy=\frac{n^2}{2}+\frac{xy}{2}\le \frac58 n^2.
\]
The objective is an integer, yielding \(5(n^2-1)/8\) as the integer bound for odd \(n\).

For attainment, take integer pair totals \(x,y\) as equal as possible, then split each of the two pairs as evenly as possible. Since \(x+y=n\) is odd, the within-pair contribution is exactly \((x^2+y^2-1)/2\), and \(xy=(n^2-1)/4\). The resulting integer objective is the bound. To realize every desired comparison on these rays while remaining regular, label the rays in the order \(0,1,3,7\). The unmodulated signed comparison \(\operatorname{sign}(r_i^{\mathsf T}W r_j)\) is transitive, negative above the diagonal in that order. Choose excess \(0\) of the plus sign over the minus sign on every even-population ray. If there is one odd-population ray, give it excess \(1\); if there are three, take their excesses \(+1,-1,+1\) in order. Every odd ray has external skew row sum zero. Every even ray has external skew row sum \(\pm1\), varying oppositely with the vertex's antipodal sign (the total signed excess of the odd rays before the even ray minus the excess after it is \(1\) or \(-1\)). Orient each cross edge by the product of the two signs times the preferred sign in the ray matrix: each contributes with the desired sign. Finish inside odd rays with regular tournaments and inside even rays with the appropriate near-regular internal scores to cancel the external values. This realizes the exact bound for all odd \(n\).

## Pfaffian-three sector: pair four equal edge budgets

The matrix for the second normal form has a perfect matching of weight \(3/2\) on the ray pairs \(01,25,37,46\). Between any two such pairs the contact block is a \(2\times2\) checkerboard of weights \(1,1/2\), in one of the two orders; these statements follow directly from the eight sign vectors. Write \(x_i\) for the total population of matched pair \(i\), and \(y_i\) for the difference of its two populations. Then, with signs \(\epsilon_{ij}=\pm1\) set by the checkerboard orders,
\[
 \Phi(x,y)
 =\frac38 n^2-\frac38\sum_i y_i^2+\frac14\sum_{i<j}\epsilon_{ij}y_i y_j
 \le\frac38 n^2,
\]
where \(\sum_{i<j}|y_i y_j|\le \tfrac32\sum_i y_i^2\). This gives the integer upper value \(3(n^2-1)/8\). Put all vertices on one matched pair and split the two populations as equally as possible: the \(3/2\) seam yields this exact value. One ray is odd and one even (empty allowed), so the signed orientation and the same regular/near-regular completion work.

Thus four viewpoints do not yield six independent one-eighth channels. The exact total comes from a four-ray paired geometry or its strictly weaker Pfaffian-three counterpart.
