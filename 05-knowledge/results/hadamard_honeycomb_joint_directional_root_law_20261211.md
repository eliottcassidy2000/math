# Joint coset law for the squared honeycomb Pfaffian

The single-coset binomial law from the seminar extends to an independent-packet description of the entire directional root-count vector. This measures the squared signed census, not uniform unsigned choices.

Let the directional quotients of a finite honeycomb cell group have orders \(a,b,c\). Label the cosets of the first direction by \(\mathbb Z/a\) in cyclic order, using either of the other directions as generator. Set \(h=\gcd(b,c)\). Let \(M_r\) count the roots in coset \(r\) when root sets are weighted by their squared signed census. Then the full vector has this law:

1. Put one root in each of the \(a\) cosets.
2. Make \(b+c-2h\) independent uniform single choices among those cosets.
3. Independently for each \(\ell=1,\ldots,h-1\) make one unordered two-coset choice with distribution
\[
 \Pr_\ell(\{r,s\})=\frac4{a^2}\sin^2\left(\frac{\pi\ell(r-s)}h\right),\qquad r\ne s .
\]
This gives the count vector, not the individual root coordinates within each coset. In particular the mixed packets in step 3 cannot put both arrivals in the same class mod \(h\). When \(h=1\), the excess over the compulsory roots is exactly multinomial.

For variables \(z_r\), let \(M=\sum_{r=0}^{a-1}z_r\), \(t_j=\sum_{r\equiv j\bmod h}z_r\), \(\omega=e^{2\pi i/h}\). The generating polynomial is
\[
 \left(\prod_r z_r\right) (M/a)^{b+c-2h}
 a^{-2(h-1)}
 \prod_{\ell=1}^{h-1}\left(M^2-
  \Big(\sum_j t_j\omega^{\ell j}\Big)\Big(\sum_j t_j\omega^{-\ell j}\Big)\right).
\]
In particular it has an exact integer determinant implementation. Let \(L\) be the \(h\)-by-\(h\) circulant with entry \(M^2\delta_{ij}-\sum_k t_k t_{k+j-i}\). The product over \(\ell\) is \(h\det L_{\hat0,\hat0}\), including the \(h=1\) convention. For different cosets the covariance is
\[
 \operatorname{Cov}(M_r,M_s)=
 \begin{cases}
 -(b+c+2h-4)/a^2& r\equiv s\pmod h,\\
 -(b+c-4)/a^2& r\not\equiv s\pmod h.
 \end{cases}
\]
The second case is empty for \(h=1\).

## Why the packets are independent

Use Cauchy–Binet in the Fourier orthonormal frame of the Pfaffian kernel. The generating polynomial is the determinant of multiplication by the coset weight \(z\), compressed to that frame. Since the weight is constant along the first step subgroup, the determinant splits into blocks indexed by restriction of a character to that subgroup. The trivial restriction block consists exactly of the \(a\) characters from the first quotient; on it the determinant is \(\prod z_r\). Each other character from the second or third quotient restricts injectively, because its annihilating step and the first step generate the group. The two cyclic restriction subgroups therefore intersect in exactly \(h\) characters, including the trivial one.

The unmatched restrictions give \(1\)-by-\(1\) blocks \(M/a\). For a matched nontrivial restriction with extensions \(\chi_B,\chi_C\), their ratio is a character of the first quotient. The ratio map from the intersection of the restriction subgroups is a homomorphism and injective: a trivial ratio would make the common character vanish on both other step subgroups, so it would be trivial. Thus \(h\mid a\), and the ratios run over exactly the subgroup of order \(h\) of the first character quotient. The \(2\)-by-\(2\) determinants are exactly the quadratic factors displayed above. Expanding each factor gives the unordered pair law. The covariance follows by adding independent packet covariances, using the sum of \(\cos^2(\pi\ell(r-s)/h)\) over \(1\le\ell<h\). The same divisor \(h\) is \(|(A\times B\times C)/H|\) in the integral root-census theorem: its characters are precisely the triples of quotient characters with product trivial on the cell group. They are uniquely specified by one of the shared restrictions.

## Exact replay

The script companion uses BigInt Bareiss arithmetic to compare the compressed determinant \(\det(D^t\,\mathrm{diag}(z)\,D)/\det(D^tD)\) to the circulant-cofactor expression. It checks 3,840 weighted readouts across cyclic and noncyclic charts, including 570 with actual mixed packets. It does not use floating-point roots of unity.
