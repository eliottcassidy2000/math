# Erdős #25: virtual first stages allow interlaced activation clocks

**Proved, restricted.** The stages in the relative gcd-orbit argument need not occupy consecutive ranges of moduli. Assign a hit to the first **periodic** stage whose minimum modulus has arrived, even if the matching rule in that stage has not itself activated yet. After truncating all moduli at the observation horizon, that virtual owner is enough for an upper bound. The method works for bounded-height signed centers and also allows incoherence with a small relative angular charge. It extends the [settled-prefix estimate](erdos25_settled_gcd_orbit_harmonic_bound_erdos_20261211.md) and [Heraclitus's ordered-stage theorem](erdos25_ordered_relative_tail_no_scale_separation_20261211.md); unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## 1. Finite-horizon statement

Partition the distinct moduli into finite stages \(D_j\), ordered by increasing minimum \(H_j=\min D_j\), not by maximum. The modulus \(m\) of a rule is its activation threshold. For each integer horizon \(X\), write \(D_j(X)=D_j\cap[1,X]\) and \(U_{j,X}\) for the full profinite union of those rule classes. Suppose every nonempty \(D_j(X)\) has an integer center \(b_{j,X}\) giving all its residues. This center may depend on \(X\). For fixed centers omit the second subscript.

Let \(Q_{j,X}\) be the lcm of the moduli in all truncated stages \(i<j\), with empty lcm one. Write \(U_{<j,X}=\bigcup_{i<j}U_{i,X}\), and set
\[
R_{j,X}=(\widehat{\mathbb Z}\setminus U_{<j,X})-b_{j,X},\qquad
w_{j,X}=\mu\big(M(D_j(X))\cap R_{j,X}^{\times}\big).
\]
Here \(M\) is the ordinary union of multiple cylinders, and \(\times\) completes each gcd orbit modulo \(Q_{j,X}\) that meets the set. The Haar widths \(\gamma_{j,X}=\mu(U_{j,X}\setminus U_{<j,X})\) telescope at every fixed horizon; always \(w_{j,X}\ge\gamma_{j,X}\).

For each actually killed \(n\le X\), let \(j(n,X)\) be the least \(j\) with both \(H_j\le n\) and \(n\in U_{j,X}\). This exists since an actual rule of modulus \(m\le n\) has \(H_j\le n\) in its stage. For \(K\ge1\), call the virtual owner bad if \(n=b_{j(n,X),X}\) or \(|n-b_{j(n,X),X}|>Kn\); let \(A_K(X)\) be these killed integers. Sufficient conditions for logarithmic density equal to the full Haar union mass \(\beta\) are
\[
\lim_{J\to\infty}\limsup_{X\to\infty}\ \sum_{j>J:\ H_j\le X} w_{j,X}=0,\qquad
\lim_{K\to\infty}\limsup_{X\to\infty}
 \frac1{H_X}\sum_{n\in A_K(X)}\frac1n=0, \tag{1}
\]
where \(H_X=\sum_{1\le n\le X}1/n\) in the denominator. In particular the second condition is free if a fixed \(C\ge0\) gives \(-C H_j\le b_{j,X}<H_j\) for every sufficiently late stage, uniformly in \(X\). Indeed \(n\ge H_j\) for a virtual owner, so its signed recentering is positive and at most \((1+C)n\); finitely many early stages may instead be handled separately with fixed centers, or directly required to have negligible contributions to \(A_K(X)\).

## 2. Why the periodic owner works

If \(i<j(n,X)\), then \(H_i\le H_{j(n,X)}\le n\). Thus \(n\) is outside **all** earlier truncated periodic stages, even if not all their individual moduli have activated. This is exactly what first **active** ownership would fail to ensure. It is legitimate to assign the point to a stage that did not actually kill it: the assignment is only for an upper bound.

In a good owner stage \(j\), set \(x=n-b_{j,X}\) and \(y=|x|\). Then \(1\le y\le KX\), \(1/n\le K/y\), and \(x\in M(D_j(X))\cap R_{j,X}\). The two signs map injectively to subsets of \(M(D_j(X))\cap R_{j,X}\) and \(M(D_j(X))\cap(-R_{j,X})\) on the positive axis. Reflection preserves gcd types, so the same saturation width \(w_{j,X}\) pays for both. Use the relative multiples estimate with horizon \(Y=\max(2,\lceil KX\rceil)\). Every prime in \(Q_{j,X}\) is at most \(X\), and
\[
\Lambda(Q_{j,X})=\sum_{p\mid Q_{j,X}}\frac{\log p}{p-1}\le 4\log Y.
\]
For example, \(\sum_{p\le Y}\lfloor Y/p\rfloor\log p\le\log(Y!)\le Y\log Y\), while \(\lfloor Y/p\rfloor\ge Y/(2p)\). The relative bound therefore gives \(O_K(w_{j,X}H_X)\) for the harmonic cost of good points virtually owned by \(j\). No bound on the numerical size of \(Q_{j,X}\) is needed.

Fix \(J\). Points virtually owned by stages \(j\le J\) belong to the **full periodic** union of the first \(J\) stages, whether or not their designated rules have activated; its normalized harmonic count tends to its Haar mass \(\beta_{\le J}\). Sum the tail bound over \(j>J\) and charge the bad owners separately. First choose \(K\) large and then take \(J\to\infty\), using (1). Finite activated prefixes give the matching lower bound because they differ from their periodic footprints at only finitely many positive integers. This proves the theorem.

If each \(b_{j,X}\) also matches every earlier truncated rule, the translated earlier survivor already consists of complete gcd orbits. Thus \(w_{j,X}=\gamma_{j,X}\) and the first condition in (1) is automatic: once \(X\) contains the first \(J\) full stages the entire remaining sum is at most \(\beta-\beta_{\le J}\). There is no modulus-range separation at all. In the positive-center globally matched fixed-center case, a genuine center change does force separation: two distinct nonnegative representatives \(b_i<H_i\), \(b_j<H_j\) matching the entire same old prefix differ by at least its lcm. The new assertion is not meant to relabel that already ordered regime.

More generally, suppose a periodic subunion \(V_{j,X}\subseteq U_{<j,X}\) is invariant under unit multiplication **after** translating by \(b_{j,X}\), with period dividing \(Q_{j,X}\). Then
\[
w_{j,X}\le
\gamma_{j,X}+\mu\big(U_{j,X}\cap(U_{<j,X}\setminus V_{j,X})\big). \tag{2}
\]
Indeed the saturation of the earlier survivor stays inside the translated complement of this invariant guard. A practical guard can consist just of the older rows matched at the current center. Formula (2) charges the part of the unmatched old cover that matters on the new stage, not the full forbidden mass of all those old rules.

## 3. Hostile activation check and infinite control

**Exact finite hostile.** Take \(D_1=\{7,22\}\) with center \(-3\), and \(D_2=\{16\}\) with center \(-157\). The centers agree modulo the first-stage period \(154\), and the three moduli are primitive. At horizon \(X=22\), the integer \(19\) lies in the first-stage periodic class modulo 22 but not in its active set (it is below 22 and does not hit the modulus 7). It actually hits the second stage since \(19+157=11\cdot16\). Charging to the first active stage would misidentify the periodic survivor. The virtual owner is stage 1, where the valid transport is \(19\mapsto22\). Both centers satisfy the bounded signed-height condition with \(C=10\).

**Incoherent, endlessly interlaced stages with nonsummable widths.** Reserve a sparse infinite sequence of primes \(M\) of convergent reciprocal sum and omit 2 and 3. In each stage \(j\) choose a large fresh finite pool of nonreserved primes \(p\ne2,3\) with \(\sum_p1/p\ge1\), taking the rule moduli \(4p\). Choose \(b_1=0\), and \(b_j=b_{j-1}+G_{j-1}\), where \(G_{j-1}\) is the lcm of the earlier \(4p\) moduli. Take the new pool above all preceding such moduli and above \(b_j\). Write \(h_j\) for its least \(4p\). This defines all the pool choices first. Then for each stage \(j\) choose a private reserved prime \(M_j\) with \(3M_j>h_{j+1}\) and add the sentinel rule \(3M_j\) centered at \(b_j\). The stage minimum remains \(h_j\). All moduli are distinct and primitive, and the prescribed stage ranges interlace forever. Since \(3\nmid G_j\), consecutive sentinel centers differ mod 3, so there is no globally coherent phase for the entire family.

At stage \(j\) use the old truncated \(4p\) rules as the guard in (2). They all match \(b_j\). Thus \(w_{j,X}\) is at most the incremental Haar width of the truncated **pool** contributions plus \(1/(3M_j)\), since the new sentinel adds at most its full width. The pool increments telescope at each \(X\), and the sentinel series is summable. The conditions hold, yet each full stage has width at least \((1-e^{-1})/4\) from its pool alone. This example tests the prescribed interlaced criterion; it could also be regrouped into the ordered main pools and a summable correction, so no separation from *every* regrouping is claimed.

**Next obligation.** Bound the angular defect \(w_{j,X}-\gamma_{j,X}\) when no settled invariant guard captures most relative overlaps, or find a height-controlled virtual owner even when the least stage has a large representative. Neither follows from the activation argument.
