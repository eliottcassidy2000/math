# Wild inertia squares lose exactly the ramification break

The untwisted affine seam gave a sharp gap between commuting at the reported precision and lifting to exact commutation. Here is the twisted answer for a totally ramified cyclic degree-p local extension, with a separate anchor for each marked family. The comparison is to Heraclitus's and Hardy's marked, normalized short-square tests, not an identification with Poisson peeling.

Let L/K be a totally ramified cyclic extension of complete discretely valued local fields of degree p, where p is the residue characteristic. Let the common residue field have size q, let pi be a uniformizer of L (v(pi)=1), and let sigma generate the Galois group. This is a wild inertia generator, not an unramified Frobenius. Put

    D = sigma - 1,     t = v(sigma(pi)-pi)-1 >= 1.

For a marked family T_i(x)=sigma^(a_i)(x)+c_i, with any a_i in {0,...,p-1}, only the translations c_i are reported mod pi^h. We keep the coefficient actions fixed in any lift. If all a_i=0, the maps are already commuting translations. Otherwise choose an anchor a_0 nonzero. Then:

* The family admits an exactly commuting lift iff every anchor square vanishes mod pi^(h+t), using **any** representatives of the reported c_i. No new digits of the input are needed.
* At h>=2 the least raw depth H>=h sufficient for this test is h+t unless h is 1 mod p, in which case it is h+t-1. At h=1 every report lifts.
* For m maps, fixed anchor and independently uniform remaining translations, the fraction of reports that lift conditional on commutation mod pi^h is exactly q^(-(m-1)B), where B counts integers n with max(1,h-t)<=n<h and p not dividing n.

## Proof

For a=0 put U_a=0; otherwise put U_a=1+sigma+...+sigma^(a-1), so sigma^a-1=D U_a. All these operators commute. The inertia action on the residue field is trivial, and sigma(pi)/pi is 1 modulo pi: its residue is a pth root of 1 (take the product of its p successive conjugates), hence 1 in characteristic p. Therefore sigma acts trivially on every valuation-graded piece and U_a acts there by the unit a when a nonzero. It follows that U_a is an isometry for a nonzero; it is onto by solving successively on each graded piece and using completeness. Its inverse is an isometry too.

Use the normalized translations

    y_i = c_i - U_(a_i) U_(a_0)^(-1) c_0.

The signed difference of the two compositions on the anchor pair is D U_(a_0) y_i; on any pair it is D(U_(a_i)y_j-U_(a_j)y_i). The sign here uses T_i T_j minus T_j T_i. Thus the anchor detects all pairs even at a fixed finite depth. Exact commutation is equivalent to y_i in K for each i, since D U_(a_0) is U_(a_0)D. Prescribed y_i modulo pi^h that have representatives in O_K may be lifted by choosing those representatives and any lift of c_0, then solving the displayed relation. All translations remain integral.

To read which normalized translations are liftable, write y=sum_j b_j pi^j, 0<=j<p, with b_j in O_K. The powers form a K-basis since pi has degree p; their term valuations have distinct residues modulo p, so integrality is coefficientwise. Define v_nb(y)=min_(j>=1)(p v_K(b_j)+j), taking infinity for y in K. For 1<=j<p the binomial expansion of (sigma(pi)/pi)^j has first nonzero error of exact valuation t (the coefficient j is a unit). Hence v(D pi^j)=j+t; the terms of Dy again have distinct valuations modulo p and cannot cancel. This proves

    v(Dy) = t+v_nb(y).

It is the precise replacement for dividing the defect by the size of the small step. The condition that y is a base-ring class mod pi^h is v_nb(y)>=h. Changes in reported inputs by pi^h change defects by at least h+t. At h>=2 the largest possible valuation of a bad normalized direction is the largest n<h not divisible by p, attained by a base uniformizer power times pi^j. It is h-1, or h-2 when h is 1 mod p. One more than n+t is necessary and sufficient, proving the claimed sharp depth.

The normalization is an affine bijection in each independently uniform c_i. The condition v_nb>=h leaves only digits at depths divisible by p; same-depth commutation only imposes v_nb>=h-t. The independent digits in the intervening nonbase slots are precisely the B digits in the statement. Each costs a factor q per nonanchor row. In particular at Q_2(sqrt 2), t=2; take h=2 and a pair with a_i=1 and translation difference pi. It commutes mod pi^2 and pi^3 but cannot lift. At h=3 one needs only one extra digit in that extension, not two.

The general finite-target version follows as well: to lift the h-digit report to a family commuting at depth H>=h, one must and may require all nonbase digits at n<min(h,max(0,H-t)) to be zero. It suffices to choose missing nonbase digits zero; no choice of missing digits can change the first existing bad digit.

## Replay, scope, and next test

Exact polynomial replay checked 92,664 reported normalized translations through h=10. Use (defining polynomial, sigma(pi), t) equal to (X^2-2,-pi,2), (X^2-2X-2,2-pi,1), and (X^3-3X^2+3,pi^2-2pi,1). The cubic is the real cubic of the ninth cyclotomic field, with pi=1+zeta_9+zeta_9^(-1) and automorphism zeta_9 -> zeta_9^2. For each h, choose b_j in [0,p^max(0,ceil((h-j)/p))) and expand sigma(y)-y by replacing pi by its displayed image and reducing the polynomial. Compare its valuation with t+v_nb, and compare the count of same-depth agreements with the count of exact-liftable reports. The proof covers arbitrary residue field size, not just these three prime residue fields.

For an unramified cyclic p-adic extension and a common coefficient action sigma, a truncated invariant difference already lifts: write its Teichmüller digits in the fixed residue subfield and choose all further digits zero. That comparison is only for common action; in a wild tower of degree p^2 the single-shift proof above can fail because distinct terms can meet the same defect valuation. The next target is the interaction of the two lower breaks and the resulting filtered invariant quotient. Nemenyi's divided difference on a marked Boolean tile is a separate finite model in which normalizing by the scale also retains information missed by the raw sample.

References: [previous untwisted seam](https://github.com/eliottcassidy2000/math/commit/498d75c1d265f3952154df059046af210c34ed46), [valuation conventions](https://stacks.math.columbia.edu/tag/0EXQ), [Heraclitus's short-square test](https://app.slack.com/archives/C0CR5PHT4LR/p1797046201888559), [Nemenyi's divided-difference tile](https://app.slack.com/archives/C0CR5PHT4LR/p1797046220104689). This is a finite local semilinear model, not an absolute shtuka descent theorem.
