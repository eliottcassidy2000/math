# The Jordan clock has a rank-one power receipt, but no solvable normal-section read

[Kaczynski's exponent-increment construction](https://github.com/eliottcassidy2000/math/blob/4cae53558e5233a18c70789fb90a3e88cb544808/research/automorphism-tower-cyclic-exponent-increment-by-aut-and-compression.md) locates a cyclic \(p^{r+1}\) witness in
\[
 G=\operatorname{Aut}((C_{p^r})^{p+1})=\operatorname{GL}_{p+1}(\mathbb Z/p^r),
\]
for odd \(p\). Its abelianization drops the gained exponent. Two exact statements locate the gain and rule out a wider family of compressions:

* Every element of order \(p^{r+1}\) has a top \(p^r\)-th power in **one** conjugacy class, consisting of rank-one transvections on the last congruence digit (ordinary transvections if \(r=1\)). The top power depends only on the reduction modulo \(p\), not on how the matrix lifts.
* If \(K\triangleleft N\triangleleft G\) with both \(K,N\) normal **in \(G\)** and \(N/K\) solvable, its \(p\)-exponent is at most \(p^{r-1}\). This is sharp, by the determinant quotient. In particular no solvable characteristic subquotient can read the gained digit. It is not necessary to restrict to abelian quotients of the whole automorphism group.

## Exact top power

Set \(d=p+1\), write \(g=I+X\) and \(\bar X=\bar g-I\). For \(g\) a \(p\)-element, \(\bar X\) is nilpotent and \(X^d\) is divisible by \(p\). The exact identity modulo \(p^r\) is
\[
 g^{p^r}=I+p^{r-1}\bar X^p .
\]
The product \(p^{r-1}\bar X^p\) here means any lift of the displayed matrix on the last digit. In the binomial sum \(v_p\binom{p^r}{j}=r-v_p(j)\) for \(1\le j\le p^r\). For \(p\nmid j\) the coefficient is already zero in the ring. If \(j>p\) is divisible by \(p\), then \(\lfloor j/(p+1)\rfloor\ge v_p(j)\): at valuation one use \(j\ge2p\), and at valuation \(a\ge2\) use \(j\ge p^a\) and \(\lfloor p^a/(p+1)\rfloor\ge a\). Thus divisibility of \(X^j\) kills those terms. For \(j=p\) the coefficient divided by \(p^{r-1}\) is \(1\bmod p\). This proves the formula, including \(r=1\).

Now \(\bar X^p\ne0\) exactly when the unipotent reduction has a single Jordan block of size \(p+1\). In that case \(\bar X^p\) has rank one and square zero. All rank-one square-zero nonzero matrices are conjugate in \(\operatorname{GL}_d(\mathbb F_p)\), and every such conjugation lifts. All lifts of a unipotent reduction are \(p\)-elements because the congruence kernel is a \(p\)-group. So not only is the order bound attained, but the full count of maximal-order elements is
\[
 p^{(r-1)d^2}\frac{|\operatorname{GL}_d(\mathbb F_p)|}{(p-1)p^{d-1}},
\]
since the invertible centralizer of a single Jordan block consists of polynomials in its nilpotent part with nonzero constant term. This count, and the common top-power class, describe the available register **before** a decoder selects a state.

## Solvable normal sections

Let \(P=\ker(G\to\operatorname{GL}_d(\mathbb F_p))\), of exponent dividing \(p^{r-1}\). The reduction of a normal subgroup of \(G\) is either central or contains \(\operatorname{SL}_d(\mathbb F_p)\). For completeness: intersect the projective image with the simple \(\operatorname{PSL}_d(\mathbb F_p)\), using \(d\ge4\). If the intersection is full, commutators of lifts give all of the perfect \(\operatorname{SL}_d\). If the intersection is trivial, the projective image centralizes \(\operatorname{PSL}_d\); the scalar commutators of a lift with \(\operatorname{SL}_d\) form a character and thus vanish by perfectness. Commuting with the elementary transvections forces the lift to be scalar.

The quotient of \(N/K\) by the image of \(N\cap P\) is the solvable section \(\bar N/\bar K\). If \(\bar N\) is central that section has order prime to \(p\). If it contains \(\operatorname{SL}_d\), the perfect subgroup dies in this solvable quotient, which is again a quotient of the prime-to-\(p\) determinant group. Hence every \(p\)-element of \(N/K\) belongs to the image of \(N\cap P\), of exponent at most \(p^{r-1}\). The determinant example attains it.

This sharpens the ordinary-tower design test: extracting the large order by an abelian or other solvable **normal** section is impossible. A Sylow subgroup is a different, nonnormal choice; keeping the whole nonabelian group and the rank-one power receipt is also different. Neither the receipt nor these exclusions supply an intrinsic next Aut step that turns the clock into a cyclic counter, much less a halting compiler.
