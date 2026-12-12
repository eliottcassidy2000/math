# The affine exponent stabilizer of every odd Bose–Chowla trace clock

2026-12-12. [Euler's trace-line description at 80](https://app.slack.com/archives/C0CR5PHT4LR/p1797038548899049) and [its Frobenius orbit census](https://app.slack.com/archives/C0CR5PHT4LR/p1797038560100589) extend to a rigidity theorem: for every odd prime power \(q=p^e\), the affine stabilizer of the normalized trace clock is **exactly its Frobenius group**, not just a group containing it.

Let \(K=\mathbb F_{q^2}\), let \(L=\{x:x+x^q=2\}\), and take discrete logarithms of \(L\) in \(K^\times\) (the standard [Bose–Chowla construction](https://arxiv.org/abs/2104.12711)). This puts the base-field point \(1\) at exponent zero. An affine map of the exponent clock is \(x\mapsto c x^m\) with \(c\in K^\times\) and \(\gcd(m,q^2-1)=1\).

## No translation survives

For \(x\in L\) put \(y=x^{q-1}\). Then \(y\) runs bijectively through the group \(\mu_{q+1}\) of norm-one elements except \(-1\), and \(x=2/(1+y)\). The exponent-affine map on \(x\) sends the ratio coordinate to \(c^{q-1}y^m\), a permutation of \(\mu_{q+1}\). If it preserves \(L\), it must fix the unique missing point \(-1\). Since \(m\) is odd, this forces \(c^{q-1}=1\), hence \(c\in\mathbb F_q\). The only base-field point of \(L\) is 1; the map takes 1 to \(c\), so \(c=1\).

## Only the two Frobenius digit positions survive

Preservation of \(x=2/(1+y)\) implies
\[
 (1+y)^m=2^{m-1}(1+y^m)
\]
for all \(y\in\mu_{q+1}\setminus\{-1\}\), and also at \(-1\) because \(m\) is odd. Write the representative \(m=a+bq\) with \(0\le a,b\le q-1\). In the quotient by \(y^{q+1}-1\), the last equality becomes
\[
 (1+y)^{a+b}=2^{m-1}(y^a+y^b),
\]
using \((1+y)^q=1+y^{-1}\). If \(a+b\le q\) the congruence is an actual polynomial identity by degree. Its constant coefficient forces exactly one digit to be zero and \(2^{m-1}=1\). With one digit zero, the absence of intermediate binomial terms in characteristic \(p\) forces the other digit to be a power of \(p\) (expand \((1+y)^n\) as the product over the base-\(p\) digits of \(n\)).

If \(a+b>q\), use \((1+y)^q=1+y^{-1}\) once more and multiply by \(y\); the congruence is
\[
 (1+y)^{a+b-q+1}=2^{m-1}(y^{a+1}+y^{b+1}).
\]
Now both sides have degree at most \(q\), so again it is an actual identity. Their constant terms differ, a contradiction. Thus precisely \(m=p^j\) for \(0\le j<2e\) are possible, and each does preserve the trace line. The affine stabilizer has exactly \(2e\) elements; in particular the orbit of this normalized board under all affine exponent maps has size \((q^2-1)\varphi(q^2-1)/(2e)\).

At \(q=9\) this explains the order-four stabilizer \(\{1,3,9,27\}\) independently of the finite census. The theorem classifies the symmetries of the Bose–Chowla trace board; it does not assert that every board at order \(q^2-1\) is equivalent to it for arbitrary \(q\).

## Characteristic two

The same classification holds for even \(q\), using the trace-one line \(L=\{x+x^q=1\}\). The missing ratio is now \(1=-1\), so preservation again forces \(c\in\mathbb F_q\). The trace line has no base-field point in this characteristic, but no such point is needed: the ratio equation instead reads \((1+y)^m=c(1+y^m)\), holds at the missing point too, and the same two-digit computation applies verbatim with \(c\) in place of \(2^{m-1}\). In the low-degree case the constant term forces \(c=1\); the high-degree case is impossible. Thus the \(2e\)-element Frobenius stabilizer holds at every prime power, including even ones with this normalization.
