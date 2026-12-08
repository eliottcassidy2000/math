# Erdős #50: resolve the lemniscate node before taking the signed landing mass

This transfers the archive's [grid-invisible lemniscate pinch](../../07-reflections/grid-invisible-pinches-are-lemniscate-nodes-kps-S107.md) and [second-moment gap viewpoint](../../07-reflections/the-lemniscate-and-the-second-moment-of-gaps-kps-S95.md) into the [weighted Vitali deletion](erdos50_vitali_event_preserving_deletion_20261208.md). The transfer concerns the node and a weighted pair estimate. The metric of the entire lemniscate is not being imposed on the primes. [Erdős #50](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/50.lean) remains open.

Let \(Y=\sum_p a_pB_p\), \(a_p=-\log(1-1/p)\), with independent Bernoulli probabilities \(1/p\). Suppose only \(\Pr(|Y-t|\le r)=O_t(r)\) as \(r\downarrow0\); any finite derivative at t gives this. Set \(L=\log(1/h)\), and fix \(1/2<\alpha<\beta<1\). Allow any prefix event E determined by primes below \(h^{-\alpha}\), including the whole forced rare profile. Denote by \(\mu_E\) the subprobability law of Y on this event, and put \(w_p=(p-1)^{-1}\).

## 1. A literal signed node coordinate, with \(o(h)\) error on the actual weights

After a deletion, put \(r=t-Y\) for the remaining deficit and \(a=a_p\) for the restoring displacement. For a marked prime \(h^{-\alpha}<p\le h^{-\beta}\), the two half-window landings have \(0<\pm(a-r)\le h\). In the contributing region \(r\asymp a>0\). Put
\[
 z=a+ir,\qquad \Re z^2=a^2-r^2=(a+r)(a-r).
\]
This is precisely the normal coordinate of the Bernoulli lemniscate node: its tangent cone is \(a^2-r^2=0\), and squaring doubles the angle. In the positive quadrant the comparison keeps both sides of the branch \(a=r\). We **do not fold its signs together**. Here the normal coordinate has meaning because one leg is a prime displacement and the other is the observed, weighted deficit.

Let \(M_h^\pm(E)\) count **with multiplicity** the probability of the corresponding half-window landing on E, once per selected prime in the power band. Then
\[
 M_h^\pm(E)=\int
 \sum_{h^{-\alpha}<p\le h^{-\beta}}
 w_p[\,r>0,\ 0<\pm(a_p^2-r^2)\le2rh\,]\ d\mu_E(Y)+o(h).
 \tag{1}
\]
The error is uniform in E. The endpoints can be made half-open at will inside the integral: the bounds below include the endpoints. There are two steps.

* **Repeated-prime error.** Exact weighted deletion gives the linear indicator \(0<\pm(a_p-r)\le h\), but initially requires \(B_p=0\) after deletion. Drop this requirement. The overcount at p is at most \(w_p^2\) times the \(\mu_E\)-mass in the corresponding window shifted by **twice** \(a_p\), because toggling the still-selected bit contributes a second factor \(w_p\). In a shell \(p\asymp P\), the weighted overlap is \(O(P^{-2}(1+hP^2/\log(2+hP^2)))\), by inverting the prime displacement and applying Brun–Titchmarsh as in the preceding note. The full shell sits at distance \(O(1/P)\) below t. Multiplying by \(O(1/P)\) and summing yields \(O(h^{3\alpha}+h^{1+\alpha}/L)=o(h)\).
* **Quadratic straightening.** On either half-window, changing the threshold from \(|a-r|\le h\) to \(|a^2-r^2|\le 2rh\) changes the prime displacement interval only within \(O(h^2/r)\) of its outer endpoint. The sign is unchanged because \(a+r>0\). In a shell \(p\asymp P\) this gives prime intervals of length \(O(h^2P^3)\), so even counting integers instead of primes the weighted overlap is \(O((1+h^2P^3)/P)\). Multiplying by the mass \(O(1/P)\) in the displaced annulus and summing gives \(O(h^{2\alpha}+h^{2-\beta})=o(h)\). The inner node itself is excluded on both sides by the strict zero bound.

Thus taking the **difference** of (1) gives a signed rational-prime window test with the exact original weights up to \(o(h)\), even when \(\alpha<30/43\), where the prime-window asymptotic used earlier is unavailable. It removes the curve-to-line loss and the deleted-label overlap loss, not the signed prime-window discrepancy.

## 2. The weighted two-prime diagonal is negligible

There is also a second-moment bound that excludes concentration in the pinched part of the two-prime geometry. For \(K=K(h)\ge1\) with \(\log K=o(L)\), consider the actual probability of landing in \(|Y-t|\le h\) on E and count each selected pair \(p<q\) in the power band with \(q/p\le K\). Its expectation is
\[
 O_{\alpha,\beta,t}\!\left(h\,\frac{1+\log K}{L}\right)=o(h).
 \tag{2}
\]
This is a mass bound, not just an address count.

Delete both p and q; the exact weight factor is \(w_pw_q\) and E stays intact. Group the smaller prime in a dyadic shell \(P<p\le2P\), and fix q. Its admissible p-window has length \(O(hP^2)\) after inversion, and weighted prime mass \(O(hP/L)\) by Brun–Titchmarsh, since \(\alpha>1/2\). All such doubly deleted landings in the same shell have \(t-Y\asymp1/P\): \(q>p\), so this bound does not widen when K grows. The remaining probability mass is \(O(1/P)\). Finally the summed q-weight in \([P,2KP]\) is \(O((1+\log K)/L)\), by the Chebyshev bound on each dyadic interval. Hence the contribution per P is \(O(h(1+\log K)/L^2)\); summing \(O(L)\) shells proves (2).

More generally for two fixed exponent intervals \(U,V\subset[\alpha,\beta]\), give the smaller prime exponent to U and the larger to V. The pair expectation divided by h has limsup \(\ll_{\alpha,\beta,t}|U||V|\): use \(O(|U|L+1)\) dyadic p-shells and q-weight \(O(|V|+1/L)\). Consequently under a hypothetical positive slope the weighted pair measure in this band cannot put mass on the diagonal of *logarithmic exponents*, even after imposing the rare prefix event. This does not assert an independent joint law.

## 3. What this eliminates, and what it leaves

At a rational non-anchor, a hypothetical positive slope forces E on all but \(o(h)\) of the landing mass if E records the earlier nested rare profile. Formula (2) therefore eliminates the entire sector with **two comparable power-band primes**, even when comparability allows a growing subpower factor \(K\). Formula (1) then keeps the two sides of each remaining marked crossing separate and replaces the arithmetic label deletion by an explicit signed test. The older proof above \(30/43\) can smooth a dominant prime and gets equal leading behavior on the sides; in this lower range Brun–Titchmarsh only bounds either side, not their difference.

The unresolved target is to exploit the arithmetic of the rare prefix to control the **well-separated** signed window contributions. Neither desingularizing the node nor ruling out the near-diagonal configurations proves that the two lobes have unequal mass, or that a full one-sided annulus average vanishes. In particular these results cannot be combined with the opening assumption of a flat tangent simply by claiming that singular geometry itself creates a discrepancy. No submission was made.

## 4. The reference lattice balances to o(h); only the prime discrepancy survives

For each \(r\) take the two curved prime windows of (1), but first replace the prime-point sum by **all integer sites** \(n\) with reference weight \(b(n)=1/((n-1)\log n)\); use the same global power band. This comparison has signed integral \(o(h)\), with no hypothesis of uniform prime distribution in short intervals. Indeed, for \(r\asymp1/P\) the error replacing sites by the continuous \(p\)-integral is \(O(1/(P\log P))\) per r: the weight is monotone, so the Riemann sum and integral differ by a bounded number of end-site weights. Away from the two global band boundaries, change variables \(a=-\log(1-1/p)\). The positive weight density is \(p(a)/\log p(a)\), because \(|dp/da|=p(p-1)\). This density is \(O(P/\log P)\) and has derivative \(O(P^2/\log P)\) in a. The two curved windows have a-lengths \(h+O(h^2P)\), immediately adjacent on either side of r. Their signed continuous mass is \(O(h^2P^2/\log P)\). The \(r\asymp1/P\) annulus has \(\mu_E\)-mass \(O(1/P)\). Summing the bounds on dyadic deficit shells gives \(O((h^{2\alpha}+h^{2-\beta})/L)=o(h)\). At the two global band boundaries use the crude per-window integral \(O(hP/L)\) instead; each boundary occupies only a bounded number of deficit shells and costs \(O(h/L)\). The artificial shell edges do not truncate the windows.

Consequently \(M_h^+(E)-M_h^-(E)\), up to \(o(h)\), is exactly the signed overlap integral with weight
\[
 \frac{[\,n\ {\rm prime}\,]-1/\log n}{n-1}.
\]
A comparison proof no longer needs to model the curvature, or to prove balance of the whole prime mass at once. It must control this **centered, signed** arithmetic discrepancy against the restricted measure, or force a discrepancy incompatible with a flat tangent. There is no claim here that the discrepancy estimate has been obtained.
