# A pole-by-pole formula for the least marked Heisenberg break

December 10, 2026. Extends the [monomial calculation](https://github.com/eliottcassidy2000/math/commit/6d1649b5) to reduced Laurent addresses, keeping the horizontal characters fixed and giving an explicit optimal twist. [Elder's classification](https://arxiv.org/abs/2303.01984) gives the broader degree-\(p^3\) ramification framework; here the input coefficients are read directly after a coordinate normalization. This is a length-one, equal-characteristic local calculation, not an assertion about the analytic Habiro puncture.

Let \(K=k((t))\), \(k\) perfect of characteristic \(p\). Let the independent marked Artin–Schreier classes have representatives \(a=\lambda t^{-m}\), \(\lambda\ne0\), \(m>0\), and \(b=b_0+\sum_{n>0,\ p\nmid n}b_n t^{-n}\). It suffices to treat \(p\nmid m\). For an arbitrary positive-break first mark, reduce it first, then set the new coordinate to \(t(a/(\lambda t^{-m}))^{-1/m}\) using the unique unit root with constant one. This makes the first representative monomial. Re-expand and reduce \(b\) in that coordinate.

**Formula.** The least attainable top upper break is the maximum of \(m\) and the following numbers, one for each \(b_n\ne0\):
\[
 B_n=\begin{cases}
     m+n, & p\mid m+n,\\[2pt]
     \max(m,n)+\min(m,n)/p, & n\ne m,\ p\nmid m+n,\\[2pt]
     m+m/p, & n=m,\ p>2,\ b_m/\lambda\notin\mathbf F_p.
     \end{cases}
\]
An odd-characteristic diagonal coefficient \(b_m/\lambda\in\mathbf F_p\) contributes no extra height. The constant term costs no more than \(m\). Thus the leading pole of the second mark need not determine the answer: at \(p=5\), the pair \(a=t^{-7}\), \(b=t^{-4}+t^{-3}\) has minimum \(10\), not \(7+4/5\); the lower pole is resonant.

## Proof and the minimizing twist

Take \(x^p-x=a,\ y^p-y=b,\ z^p-z=bx+c\). These equations give the marked group \(U_3(\mathbf F_p)\): the automorphisms have the familiar form \((x,y,z)\mapsto(x+i,y+j,z+i y+h)\). Equivalently the resulting homomorphism surjects because its horizontal image is full and the commutator generates the center. All other lifts differ by a central \(\mathbf F_p\)-character of \(K\), so vary \(c\) over the Artin–Schreier classes.

Over \(E=K(x)\), normalize \(v_E(t)=p\), \(v_E(x)=-m\). The inverse Herbrand function above \(m\) is \(\psi(v)=m+p(v-m)\), and a downstairs character of break \(v>m\) restricts to break \(\psi(v)\). A reduced pole prime to \(p\) determines the cyclic break. For \(l=m+n\) divisible by \(p\), the term \(b_n t^{-n}x\) has exact \(E\)-break \(pn+m=\psi(l)\), prime to \(p\); no downstairs class restricts to that break, as \(l\) is divisible by \(p\). Leave it untouched.

Otherwise let \(j\in\{1,\ldots,p-1\}\) satisfy \(mj\equiv l\pmod p\), put \(r=(mj-l)/p\), and take
\[
 c_n=(\lambda b_n/j)t^{-l},\qquad
 w_n=\beta t^r x^j,\qquad \beta^p=b_n/(j\lambda^{j-1}).
\]
Here \(j\ge2\), as \(n\) is prime to \(p\). Indeed
\[
 w_n^p=(\lambda b_n/j)t^{-l}(1+\lambda^{-1}t^m x)^j .
\]
Subtract \(w_n^p-w_n\) from \(b_n t^{-n}x+c_n\). The constant and linear terms cancel, leaving \(w_n\) of pole order \(l\) and the quadratic term of pole order \(\gamma_2=pl-2(p-1)m\); its coefficient is nonzero since \(2\le j<p\). Higher terms have strictly smaller orders than the quadratic term. Because \(\gamma_2-l=(p-1)(n-m)\), for \(n\ne m\) the larger is the actual prime-to-\(p\) pole order. Its inverse Herbrand image is exactly the stated nonresonant number. When \(n=m\), one has \(j=2,r=0\); the remainder is exactly \((\beta-b_m/(2\lambda))x^2\), which vanishes precisely for \(b_m/\lambda\in\mathbf F_p\). Otherwise its break is \(2m\) over \(E\), or \(m+m/p\) downstairs.

Take \(c_*=\sum c_n\) over all nonresonant \(n\). The nonzero contributions above \(m\) have pairwise distinct breaks: the resonant numbers are distinct integers divisible by \(p\); the others with \(n<m\) lie strictly below \(m+m/p\); those with \(n>m\) lie strictly above \(m+m/p\). Each of those two ranges has distinct values as \(n\) varies. Thus the top cannot cancel even if the Laurent coefficients themselves have algebraic relations. The \(y\)-character cannot raise the maximum: if its break downstairs exceeds \(m\) it is the largest exponent \(n>m\), whose contribution \(B_n\) already exceeds \(n\). If no such pole occurs, its restriction has break at most \(m\); the constant term of \(bx\) also has \(E\)-break at most \(m\).

No further central twist can lower a top break above \(m\), because it is either nonintegral or an integer divisible by \(p\), unlike a positive downstairs cyclic break. A larger cyclic break raises it, so all optimizing twists are the single coset of \(c_*\) modulo downstairs characters with break at most the computed optimum. If the optimum is \(m\), the first marked character itself rules out anything smaller and the same coset description follows from restriction above \(m\).

## Split tame descent

For \(u=t^e\) with \(e\mid p-1\), suppose the representatives \(a,b\) are eigenvectors under \(t\mapsto\zeta t\) with scalar weights in \(\mathbf F_p^\times\). The coordinate normalization is equivariant: the unit whose root is taken is invariant. Reduction by \(p\)-th powers preserves the weight. Each term of \(c_*\) has the product weight because its exponent is \(m+n\). Scale \(x,y\) by their weights and \(z\) by the product to extend the tame action to the minimizing lift. Hence the least mixed highest positive break downstairs is the displayed value divided by \(e\), by the tame Herbrand function. This assertion fixes the two horizontal marks and their split tame action.
