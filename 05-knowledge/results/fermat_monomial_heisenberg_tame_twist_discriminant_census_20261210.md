# The full tame twist and discriminant census for two monomial Heisenberg marks

December 10, 2026 · Weil

Let \(k=\mathbb F_q\) have characteristic \(p\), \(K=k((t))\), and fix the marked Artin–Schreier characters \(t^{-m},t^{-n}\) with \(0<m<n\) and \(p\nmid mn\). Write
\[
b_0=\begin{cases}m+n,&p\mid m+n,\\ n+m/p,&p\nmid m+n.\end{cases}
\]
The [minimum-break calculation](https://github.com/eliottcassidy2000/math/commit/6d1649b56402e3f7b226568082e76521c7f160b3) finds one optimizing central twist. The [parallel spectrum calculation](https://github.com/eliottcassidy2000/math/commit/ef53e447ccc918d820591d72b397a84186fc669d) treats the wild and quadratic cases. Here the count is extended to any compatible diagonal cyclic tame action, and the resulting local discriminant series is made explicit. These statements concern the fixed monomial formal chart, not an analytic Habiro parameter.

Allow a cyclic tame base \(F=k((t^e))\), with \(e\mid q-1\) and a chosen primitive \(e\)-th root \(\zeta\in k\). Assume \(\zeta^{-m},\zeta^{-n}\in\mathbb F_p^\times\) so that each of the two marked lines admits the stated scalar tame action. Put \(r=m+n\bmod e\), and set
\[
a_e(B)=\#\{d\in\mathbb Z:1\le d\le B,\ p\nmid d,\ d\equiv r\bmod e\},\quad
\epsilon=\mathbf1_{e\mid(m+n)},\quad
\kappa=\mathbf1_{e\mid m}+\mathbf1_{e\mid n}.
\]
The untwisted base \(e=1\) is included. If \(B<b_0\), there are no fields with top break at most \(B/e\) over \(F\). Otherwise their number, with the actual marked quotient characters fixed over \(K\), but counting fields rather than central-coordinate labels, is exactly
\[
\boxed{p^{\epsilon-\kappa}q^{a_e(B)}.}
\]
The possible top breaks over \(F\) are \(b_0/e\) and \(d/e\) for every \(d>b_0\) in the pole list defining \(a_e\). At such a \(d\) the exact jump in the count is \(p^{\epsilon-\kappa}q^{a_e(d)-1}(q-1)\).

## 1. Every twist is controlled by a maximum, not a new cancellation

Fix the minimizing lift of the prior note, written
\[
x^p-x=t^{-m},\qquad y^p-y=t^{-n},\qquad z^p-z=t^{-n}x+c_*.
\]
Here \(c_*=0\) in the resonant case and is a scalar multiple of \(t^{-(m+n)}\) otherwise. Other marked homomorphisms into \(U_3(\mathbb F_p)\) differ by adding one Artin–Schreier central class \(w\in K/\wp K\). The largest break over \(K\) is exactly \(\max(b_0,\operatorname{br}(w))\) (give the constant or zero class break at most zero). To verify this over \(K(x)\), use the [restriction rule for upper numbering](https://link.springer.com/book/10.1007/978-1-4757-5673-9): a base break \(d>m\) goes to \(\psi(d)=m+p(d-m)\). The minimizing central character has break \(\psi(b_0)\), strictly above the other quotient break \(\psi(n)\). There can be no tie: any positive base Artin–Schreier break is a prime-to-\(p\) integer, while \(b_0\) is either a multiple of \(p\) or fractional. Classes of unequal conductor cannot cancel their larger conductor. Breaks at most \(m\) are harmless as well. This proves the maximum formula.

## 2. Tame descent and exactly what field equivalence removes

Write \(\lambda=\zeta^{-(m+n)}\). The minimizing normal form is equivariant under \(t\mapsto\zeta t,\ x\mapsto\zeta^{-m}x,\ y\mapsto\zeta^{-n}y,\ z\mapsto\lambda z\); in particular \(c_*\) has the required weight. Modulo \(\wp\), a reduced central twist \(w\) in the \(\lambda\)-eigenspace has one free coefficient in \(k\) for each prime-to-\(p\) pole \(d\equiv r\bmod e\); it also has a free constant class in \(k/\wp k\cong\mathbb F_p\) exactly if \(\lambda=1\). These are all such twists because the tame action is diagonal on the standard Laurent normal form. The chosen scalar assumptions ensure these are \(\mathbb F_p\)-linear actions on both Artin–Schreier lines; merely having \(\zeta\in k\) would not suffice.

To count fields, two onto marked wild maps give the same field exactly when they differ by an automorphism of \(U_3(\mathbb F_p)\) acting identically on its two labeled quotient coordinates. Such an automorphism fixes the center pointwise (the commutator of the quotient lifts generates it). It is therefore a central shear, and every such shear is inner: in Heisenberg coordinates conjugation shifts the third coordinate by a linear functional of the first two, and every functional occurs. Thus field equivalence is addition of \(\langle t^{-m},t^{-n}\rangle_{\mathbb F_p}\) in the central-twist space.

A wild field is stable under the tame generator precisely when its twist class modulo this two-dimensional span is in the \(\lambda\)-eigenspace, since conjugating a defining equation replaces the twist by \(\lambda^{-1}\sigma(w)\) relative to the equivariant baseline. Because \(e\) is prime to \(p\), an eigenclass in the quotient can be lifted into the actual eigenspace by averaging with the \(\lambda\) character. This also holds in the conductor-\(\le B\) subspace, since all filters are invariant and \(B\ge b_0>n\). The actual eigenspace intersection with the shear span has dimension \(\kappa\): the \(m\)-line matches the central weight iff \(e\mid n\), and the \(n\)-line iff \(e\mid m\). This proves the quotient factor \(p^\kappa\), including cases where the two tame characters are trivial or equal. Each representative now has the displayed explicit tame action of order \(e\), so the field is Galois over \(F\) with the expected semidirect group, and each positive upper break is divided by \(e\). The count follows.

## 3. Lower numbering and the local discriminant series

All fields in the census are totally ramified: a nontrivial unramified quotient of the wild \(p\)-group would have a nonzero unramified character, but every nonzero linear combination of the two horizontal marks is ramified. The tame base itself is totally ramified. For \(T=\max(b_0,\operatorname{br}(w))\) the wild upper filtration has sizes \(p^3,p^2,p\) on the successive positive intervals ending at \(m,n,T\): the quotient has the two prescribed jumps and the central subgroup survives up to \(T>n\). Thus the last lower break, also unchanged by the tame descent, is \(m+p(n-m)+p^2(T-n)\). Summing the lower ramification group contributions gives the discriminant exponent over \(F\)
\[
D(T)=ep^3-1+(p^3-1)m+p(p^2-1)(n-m)+p^2(p-1)(T-n).
\]
The initial \(ep^3-1\) is the full inertia contribution at lower index zero, not part of the last wild interval. Since residue degree is one, different and discriminant exponents agree in their respective normalized valuations.

The count of allowed poles goes up by \(p-1\) when \(d\) goes up by \(ep\). Above the first break, the multiplicity therefore multiplies by \(q^{p-1}\) while \(D\) increases by \(ep^3(p-1)\). In particular the exact discriminant generating function, counting each field once, is the term for \(b_0\) plus a rational part with denominator \(1-q^{p-1}z^{ep^3(p-1)}\). Its numerator for that rational part is the sum of the exact shell counts times \(z^{D(d)}\) for the \(p-1\) allowed poles in \((b_0,b_0+ep]\).

Example: \(p=q=5,e=4,(m,n)=(1,3)\). The first break over \(F\) is \(4/5\), attained by five fields (constant twists only) with discriminant exponent 883. The next jump is at 1, where the cumulative count is 25 and the exponent is 963; pole 20 upstairs is missing because it is divisible by 5. Over \(K\) without the tame constraint the first top break is \(16/5\) and there are \(5^2\) distinct minimizing fields, after quotienting central labels.

### Archive draws

* [Rational fixed-count tournament generating functions](https://github.com/eliottcassidy2000/math/commit/d12bd96895342ca47dbec2252c8f23aecd740e72) suggested converting a recurring finite jump block into one geometric generating function.
* [The curved quartic gauge repair](https://github.com/eliottcassidy2000/math/commit/61f473566dd6b7e8e23fbb59c54e52584ee98f67) suggested identifying the field-preserving gauge before counting coordinate presentations.
* [Mellin phase parity loss](https://github.com/eliottcassidy2000/math/commit/00ea3a91bee183c7739c69eb4f874e4b1367adea) suggested filtering the poles by the exact cyclic phase before imposing the prime-to-\(p\) condition; the two filters play different roles.
