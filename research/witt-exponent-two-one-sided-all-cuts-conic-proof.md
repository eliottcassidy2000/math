# One conic proves the exact one-sided Witt cap at every exponent-two cutoff

The [order-75 one-sided cap](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/sources/hardy-witt-order75-sharp-one-sided-slot-cap.md) was obtained by detecting a full-rank specialized matrix. A rational curve gives a nonenumerative lower bound for **every odd prime and every raw cutoff** at depth three, exponent e=2.

**Theorem.** Let both X and X−Y tests have raw cuts \(q_0,q_y\). Any nonzero source polynomial that passes them has original X-slot weighted degree at least \(\lceil(q_0+q_y)/2\rceil\), even with arbitrary degree in Y. At a common raw cut q in all three sectors, the sharp one-sided cap is q except when q is odd and \(q<p\), in which case it is q+1. In particular the one-sided lower bound 75 at p=5 follows without a rank computation. This does not determine a simultaneous pair of binding caps.

## A common curve for the two relevant valuations

Work over the spectator field \(K(Y_0,Y_1,Y_2)\); its nonzero elements are units for the X and X−Y tests. Write \(y=Y_0\), \(x=X_0\), \(J=X_1\), \(H=X_2\) and use the conic
\[
 z^2=x(x-y).
\]
Its two marked places \(x=0\) and \(x=y\) have z as uniformizer; x and x−y respectively have order two. With parameter \(v=z/x\), one has \(x=y/(1-v^2),\ z=yv/(1-v^2)\), so x and z have at most simple poles at \(v=\pm1\) and no other poles. The two marked places correspond to \(v=\infty,0\).

First select \(f(x)\) of degree at most p with
\[
 f(x)\equiv0\pmod{x^{(p+1)/2}},\qquad
 f(x)\equiv Y_1+C_1(x-y,y)\pmod{(x-y)^{(p+1)/2}}.
\]
Here \(C_1\) is the first Witt addition carry in \(X=(X-Y)+Y\). The degrees of the two coprime modulus polynomials add to p+1, so ordinary CRT gives f. Over an additional independent parameter \(\alpha\), send
\[
 J\longmapsto f(x)+\alpha z^p .
\]
Both tested first tails then have order at least p at their respective places. The substitution has at most pole p at each of \(\pm1\).

For the top digit use the [original depth-three normal basis](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md). In a collapsing slot with head s, first tail t and top digit U_2, the raised coordinate is
\[
 \mathcal R=s^{p^2}U_2-\tfrac14 t^{2p},
\]
with raw order \(3p^2\). At the first marked place prescribe the regular local target \(J^{2p}/(4x^{p^2})\) for H, using the already substituted J. At the second place let \(s=x-y,\ t=J-Y_1-C_1(s,y)\) and prescribe \(Y_2+C_2(s,y,t,Y_1)+t^{2p}/(4s^{p^2})\). Here \(C_2\) is the actual polynomial second Witt addition carry. Both targets are regular because the numerators have order at least \(2p^2\) and the corresponding denominator has exactly \(2p^2\).

Choose a polynomial \(G=g_0(x)+z g_1(x)\) matching both local targets modulo \(z^{p^2}\), with \(\deg g_0\le p^2,\ \deg g_1\le p^2-2\). This follows by elementary interpolation: at either place separate a target into its even and odd z-parts. The even part is a series in the local head (since \(z^2=x(x-y)\) has a simple zero as a polynomial in that head), and the odd part is z times such a series. The two even jet lengths are each \((p^2+1)/2\), the two odd-coefficient jet lengths each \((p^2-1)/2\). Apply CRT twice in \(K(Y,\alpha)[x]\).

Send \(H\mapsto G+\beta z^{p^2}\) for an independent \(\beta\). This matches the local targets to the stipulated precision and has poles of at most order \(p^2\). Both raised coordinates now have order at least \(3p^2\): subtract the target first, then multiply by the collapsing head to power \(p^2\). In each chart the top digit is regular. The substitution is injective on the polynomial carrier over the spectator field: x is transcendental, J depends linearly and nontrivially on independent \(\alpha\), and H depends linearly and nontrivially on independent \(\beta\).

## Count zeros against poles

Each normal monomial, in either collapsing chart, acquires at least its original raw order: the orders of head, first tail, top digit and raised coordinate are bounded below by \(2,p,0,3p^2\) respectively. Thus any passing polynomial maps to a nonzero rational function with zeros of orders at least \(q_0,q_y\) at the two marked places. If its original X cap is M, substitution allows poles of order at most M at each of \(v=\pm1\), and none elsewhere. Hence \(q_0+q_y\le2M\). This argument uses the *real* second carry when fitting the top digit. A linearized shear would not be a justification of the same implication.

## Attainment with one unrestricted slot

For equal q even, the head polynomial \([x(x-y)]^{q/2}\) has original X degree q and passes both cuts. For odd \(q\ge p\), the polynomial
\[
 (J-f(x)) [x(x-y)]^{(q-p)/2}
\]
passes them with degree at most q, by the two first-tail divisibilities used to construct f. In the Y sector multiply these witnesses by a nonzero Y-only polynomial to clear denominators and, if needed, raise the Y-head order. This does not affect the X cap or reduce either of the other two valuations, since Y is their spectator. If q is odd below p, a putative cap q would allow only head polynomials; then each of the two linear factors needs exponent \((q+1)/2\), requiring degree q+1. The displayed head construction with that exponent attains it. The case q=0 is the constant.

The conic here is a **test curve with two marked branches and two poles**. It is not the [conic generated by the weight-115 witness](https://github.com/eliottcassidy2000/math/blob/c4b3a1040db10474018a2615056feeaa8d21a604/research/witt-order75-conic-cancellation-exact-all-product-caps.md), whose three marks measure transported slot caps. The common rule is to keep marked local orders before comparing global degree. This proof uses the pinned local Witt normal form; it does not run Lean, construct a joint two-cap witness at its lower bounds, or identify an absolute shtuka.
