# All finite Witt-return comparisons may glue; an integer lift can still fail

[The finite-cycle LCM projectors](mc3-all-anchors-signed-gluing-by-lcm-projectors.md) are an arithmetic model here, not merely a comparison of two pictures. In the [Dress–Siebeneicher cyclic Burnside/necklace description of big Witt vectors](https://www.math.uni-bielefeld.de/~sieben/lothar/burnside_ring_of_cyclic_group.pdf), completion of the signed cycle group gives
\[
 W(\mathbb Z)=\prod_{s\ge1}\mathbb Z\,C_s,\qquad
 C_s\ \longleftrightarrow\ (1-T^s)^{-1}.
\]
An integer coefficient on \(C_s\) is an Euler-product exponent. Its additive ghost at n is \(G(n)=\sum_{s\mid n}s\,b_s\), and \(\Pi_a C_s=\gcd(a,s)C_{s/\gcd(a,s)}\) is the actual big-Witt Frobenius \(F_a\): its nth ghost is \(G(an)\). This also follows directly from the displayed ghost formula. It is **not** a claim that the arbitrary donor-polynomial ring in Project 11 is this integer necklace ring.

The least-length section and the LCM projectors of the finite calculation extend additively and continuously to the completion: a reported cycle length has only finitely many source lengths for a fixed return \(a\). Thus for any **finite** family of returns, separate integral liftability and pairwise equality on the least common returns are sufficient for a common element of \(W(\mathbb Z)\). The following example shows why this finite conclusion does not pass to all primes, even when the named ghost values are small integers.

## An explicit coherent all-prime counterexample

Build integers \(G(n)\) for \(n\ge2\), never defining an integer \(G(1)\).
- For an odd prime \(p\), put \(G(p)=(p-1)/2\), and put \(G(2)=0\).
- For composite n, choose \(0\le G(n)<n\) by CRT from
\[
 G(n)\equiv G(n/p)\pmod{p^{v_p(n)}}\quad(p\mid n).
\]
Every parent here has index at least two, and the moduli are coprime. Thus every \(G(n)\) has the simple pointwise height bound \(0\le G(n)<n\).

For each prime p define \(Y_p\) by its ghosts \(H_p(k)=G(pk)\). This is integral: the ghost criterion over \(\mathbb Z\) is
\[
 H(k)\equiv H(k/r)\pmod{r^{v_r(k)}}\quad(r\mid k).
\]
Necessity follows from the necklace formula; sufficiency follows by Möbius inversion, grouping each \(r\)-power pair to show \(k\mid\sum_{d\mid k}\mu(d)H(k/d)\). The prescribed \(G\) meets the criterion because every parent of \(pk\) queried for \(r\mid k\) is at least two.

Each \(Y_p\) is **separately in the image of \(F_p\)**, not just integral. For \(p\mid k\), in the Möbius formula for the necklace exponent of \(Y_p\) at k, group divisors with and without p. Each paired difference is \(G(pk/d)-G(k/d)\) with \(p\nmid d\), divisible by \(p^{v_p(k)+1}\) by construction. The resulting coefficient is therefore divisible by p, exactly the image criterion for the p-return when \(p\mid k\). The other coefficients have no such restriction. The reports satisfy \(F_qY_p=F_pY_q\) for all p,q, since the ghosts on both sides are \(G(pqk)\).

If \(X\in W(\mathbb Z)\) lifted every report, its first ghost \(x\) would satisfy \(x\equiv(p-1)/2\bmod p\) for every odd prime p. Thus every odd prime would divide \(2x+1\), impossible for an integer. This also explains the gluing failure: the profinite first ghost exists, but its odd components are the nonintegral rational \(-1/2\). In fact a lift exists in \(W(\widehat{\mathbb Z})\) by taking that first ghost (and 2-adic component zero) and keeping the higher ghosts \(G(n)\); Möbius inversion works componentwise, since all required congruences hold. The diagonal integer carrier, not the finite comparison law, is what fails.

## Exact archimedean price for finite odd-prime sets

For a finite set S of odd primes put \(P=\prod_{p\in S}p\). Every common integer lift of those reports has
\[
 |G_X(1)|\ge (P-1)/2 .
\]
Indeed \(2G_X(1)+1\) is an odd nonzero multiple of P. The bound is **attained**: finite gluing gives some integer lift, and changing it by the common kernel element
\[
 K_S=\prod_{p\in S}(pC_1-C_p)
\]
changes its first ghost by exactly P and changes none of the S reports. Here the product is the Witt/cycle product; every \(F_p\) is multiplicative, and \(F_p(pC_1-C_p)=0\). Thus select the centered first ghost \((P-1)/2\). The logarithmic height of a necessary common coordinate grows by essentially the **sum of the prime logs**, even though the local ghosts are pointwise bounded in their index and all overlaps commute.

This is a concrete boundary for the absolute-shtuka effort. Pairwise compatibility, separate integral liftability and existence on every finite prime set do not supply a global integral lift or its height. A comparison category that passes from signed cycle/Frobenius data to the arithmetic setting must keep an archimedean control strong enough to rule out this profinite-only branch. It is an obstruction in a simple honest Witt carrier, not a counterexample to a released arithmetic theorem or an identification of its missing object.

[Replay](../experiments/witt-all-finite-gluings-height-obstruction.js): 742 first-return integrality checks and explicit finite lifts for three prime sets, through ghost index 512.

## Complete all-prime obstruction group and the one height test that suffices

Let \(\mathcal D\) be the abelian group of all prime families with separate integral lifts and pairwise equal least-return reports. Any family determines **one** higher ghost list \(G(n)\) for \(n>1\): choose a prime p dividing n and read the \(n/p\)-th ghost of \(Y_p\); pairwise overlap makes the choice immaterial. For a composite n and any \(r\mid n\) prime, choose a prime \(q\mid n/r\). Since \(Y_q\) has an integral preimage, both \(G(n)\) and \(G(n/r)\) are ghosts in that preimage, so they satisfy the full \(r^{v_r(n)}\) congruence. Thus the all-prime obstruction can occur **only at index 1**. There is an exact sequence of additive groups
\[
 0\longrightarrow W(\mathbb Z)\xrightarrow{(F_p)_p}\mathcal D
 \xrightarrow{\ \rho\ }\bigl(\textstyle\prod_p\mathbb F_p\bigr)/\operatorname{diag}\mathbb Z\longrightarrow 0,
 \qquad
 \rho((Y_p))=(G(p)\bmod p)_p\bmod\operatorname{diag}\mathbb Z.
\]
The middle kernel assertion is precisely the ghost criterion with the only missing comparisons \(G(p)\equiv G(1)\bmod p\). The first map is injective: equal reports fix every \(G(n)\), n>1, and two integral first ghosts satisfying the comparisons differ by a multiple of every prime. Surjectivity on the right uses the same recursive CRT construction above starting from *arbitrary* residues \(G(p)\bmod p\); the Möbius check of separate liftability is unchanged. No higher ghost extension is left to guess.

Equivalently in this model, a uniform archimedean bound on the first ghost of a lift over every finite prime set is necessary and sufficient for a common **integral** lift over all primes, since the finite sets of integer candidates of bounded height have the finite intersection property. This does not say one first-ghost bound suffices for an arbitrary coefficient-ring or filtered source problem. It identifies exactly which missing height datum converts profinite gluing into integral gluing in the integer necklace ring.
