# Hall-defect Smith spectra from transversal polynomials

The [ambient Hall-block Smith splitting](https://app.slack.com/archives/C0CR5PHT4LR/p1796876038970159) says exactly how each failing outside index removes a reservoir spectrum. This note packages the complete loss into one polynomial, computes it for overlapping sunflower neighborhoods, and proves a sharp incremental rule for two damaged stars.

Take a complete core with a named untouched reservoir \(R\), \(|R|=s\ge2r+1\). The marked vertices \(W\) are independent; their neighborhoods are in the other core labels \(U\), \(|U|=b\). For \(I\subseteq W\), \(J\subseteq U\), mark the outside index \(I\cup J\) as a failure if \(I\) cannot be matched injectively into \(U\setminus J\). Define the loss polynomial
\[
 \mathcal F(z)=\sum_{\text{failing }(I,J)}z^{|I|+|J|}.
\]
The number of newly free integral slots is
\[
 [z^r]\,\mathcal F(z)(1+z)^{s-1}.
\]
For \(j\ge1\), the number of slots of order **at least** \(2^j\) that are erased from the full finite Smith spectrum is
\[
 [z^{r-2j}]\,\mathcal F(z)(1+z)^{s-1}.
\]
These expressions follow directly by matching the degree in the reservoir block. Consecutive layer differences give the number of lost slots of exact order \(2^j\).

## General transversal formula

For each \(I\), let \(M_I\) be the [transversal matroid](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69bn3p147_a1b.pdf) on \(U\) whose independent sets admit a matching into \(I\). The complement \(U\setminus J\) passes just when its rank is \(|I|\). If \(M_I\) has rank smaller than \(|I|\), that marked choice never passes. Otherwise it passes exactly for spanning complements. The subset definition of the Tutte polynomial gives
\[
 \mathcal F(z)=(1+z)^{b+|W|}
  -z^b\sum_{I:\,\mathrm{rank}(M_I)=|I|}
         T_{M_I}(1,1+z^{-1}).
\]
Indeed \(T(1,y)=\sum_{S\ {\rm spanning}}(y-1)^{|S|-|I|}\), and multiplying by \(z^b\) gives exponent \(b-|S|+|I|\), the size of the corresponding outside index. Thus only the spanning-subset specializations are needed, not the full ordinary matching counts or the identity of an actual chosen injection.

## Sunflower neighborhoods

Suppose the marked neighborhoods share a common trunk of size \(c\) and have disjoint petals of sizes \(a_i\), with \(u_0\) other core labels outside the reservoir and all neighborhoods. For a given outside index, selected marks with at least one surviving petal vertex can be served independently, leaving one unit of common-trunk demand for each selected mark whose whole petal was deleted. Thus
\[
 \mathcal F(z)=(1+z)^{u_0}
    \sum_{k=0}^{c}\binom ck z^{c-k}
    \sum_{h>k}[y^h]\prod_i\left((1+z)^{a_i+1}+(y-1)z^{a_i+1}\right).
\]
Here \(k\) is the surviving common-trunk capacity, \(h\) the number of selected marks needing it. A petal contributes \((1+z)^{a_i}\) for an unselected mark, \(z((1+z)^{a_i}-z^{a_i})\) for a selected mark with a survivor, or \(yz^{a_i+1}\) for a selected mark with all petal vertices gone. This yields a direct multi-mark loss calculation without running a Hall test for each individual index.

## Two stars: the exact cost of one more overlap

Let the two fixed degrees be \(a,d\), their overlap size \(c\), and \(u=a+d-c\) the union size. Keep \(b\) fixed. Write \(\mathcal F_c\) for the loss polynomial. For a pair of selected marks the ordinary failures are complete deletion of either neighborhood. Their overlap deletes the union. The additional failure has exactly one surviving vertex in the union, and that vertex is common to both marks. Hence the \(c\)-dependent portion of \(\mathcal F_c\) is
\[
 z^2(1+z)^{b-u}\bigl(cz^{u-1}-z^u\bigr).
\]
All singleton failure terms and the two positive neighborhood-deletion terms are independent of \(c\). When the prescribed overlap increases from \(c\) to \(c+1\), with both patterns feasible, subtraction gives the exact identity
\[
 \mathcal F_{c+1}(z)-\mathcal F_c(z)=(c+1)z^u(1+z)^{b-u}.
\]
Thus every individual size count increases weakly, and the effect on the number of lost ambient Smith slots at level \(2^j\) is precisely
\[
 (c+1)\binom{b+s-1-u}{r-u-2j}.
\]
At \(j=0\) interpret this as the increment in free rank. For \(j\ge1\) it applies to the cumulative order-\(2^j\) layer. At a given overlap step, **the first swap order that sees the collision in its \(2^j\) layer is \(u+2j\)**. Degree data alone only give the singleton terms; the first genuinely relational effect leaves a separate, exact spectrum of losses.
