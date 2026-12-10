# Erdős #25: the exact failure locus for bounded-width localization

**Proved (method boundary).** For two shared coordinate blocks, consider the pointwise width \(w(x)\): the supremum of the sizes of inclusion-antichains of distinct projected cylinders containing an address \(x\). Write \(K\) for the addresses with no neighborhood on which \(w\) is bounded.

* If \(w(x)\) is finite **everywhere**, the possible \(K\) are exactly the closed nowhere-dense sets.
* If \(w(x)\) is finite **Haar-almost everywhere**, the possible \(K\) are all closed sets. In particular \(K\) can be the entire shared face.

The realizations use squarefree, distinct moduli, arbitrarily large prime rank, and at most three coordinate blocks per rule. Their reciprocal-modulus sum diverges, yet their activated unions have **natural density equal to Haar measure**, which can be positive and arbitrarily small. Thus they separate two width hypotheses of the [higher-face stopping approach](erdos25_higher_face_rainbow_stopping_erdos_20261210.md); they do not refute [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). Using squarefree full moduli and unbounded prime rank also keeps these examples outside a bounded exponent-one rank hypothesis.

## 1. Necessity is categorical, not a Haar nullity assertion

For each integer \(m\), \(\{w\ge m\}\) is open: it is the union of the intersections witnessing an \(m\)-element antichain, and each witness is a finite intersection of clopen cylinders. The set \(K=\bigcap_m\overline{\{w\ge m\}}\) is therefore closed. If \(K\) contains a nonempty open set \(O\), then every \(\{w\ge m\}\cap O\) is open dense in \(O\). By Baire their intersection is dense in \(O\); it consists of addresses of infinite width. So everywhere-finiteness forces \(K\) to have empty interior. Almost-everywhere finiteness has no such consequence.

## 2. Realizations with synchronized activation

Partition an infinite collection of primes into two infinite sets \(P,Q\) and an infinite spare set \(R\) whose reciprocal prime sum diverges. Set
\[
 X=\left(\prod_{p\in P}\mathbb Z/p\mathbb Z\right)
 \times\left(\prod_{p\in Q}\mathbb Z/p\mathbb Z\right),
\]
with its normalized product measure. Enumerate each of \(P,Q\) and use the two prefix chains as a clopen rectangle basis. This is a compact metrizable perfect space; fix a compatible metric. The use of prime prefix chains instead of powers of two fixed primes gives squarefree moduli. These finite-coordinate models may equally be regarded as cylinders in the profinite block spaces, by pulling back along reduction modulo each prime; local boundedness there has failure set equal to the inverse image of the one on \(X\).

Suppose \(K\) is nonempty and closed. List basic rectangles meeting \(K\), each infinitely often. At step \(j\), choose a nonempty basic rectangle \(B_j\) in the scheduled rectangle, entirely within distance \(2^{-j}\) of \(K\), and with \(\mu(B_j)<\varepsilon 2^{-j}\). Its depths in both prefix chains can be at least \(j\). If \(K\) is nowhere dense and everywhere-finiteness is desired, take \(B_j\) disjoint from \(K\) and from the preceding packets. This is possible near the chosen point of \(K\) because the finitely many preceding packets are closed and miss \(K\), and the complement of \(K\) is dense. In the almost-everywhere version no disjointness is required. For empty \(K\), use just one packet with depth arbitrarily large, or a countable disjoint sequence of packets of uniformly bounded width (for unbounded prime rank).

If \(B_j\) has prefix depths \((u_j,v_j)\), choose one common center in \(B_j\) and take the \(j+1\) centered subrectangles with depths
\[
       (u_j+i,\ v_j+j-i),\qquad 0\le i\le j.
\]
They are incomparable by inclusion, since increasing one depth decreases the other, and their intersection contains the center. For the empty-\(K\) version with countably many packets, use just one centered subrectangle per disjoint packet. The packet supports \(B_j\) contain every tag. Consequently a point in only finitely many packets has finite width. This holds everywhere for the disjoint construction, and Haar-almost everywhere otherwise by summability. Outside \(K\), a sufficiently small neighborhood misses all but finitely many packets (their distance to \(K\) tends to zero), so has bounded width. Every neighborhood of every point of \(K\) contains the centers of packets with arbitrarily large \(j\), so has no uniform bound. This proves the desired exact locus.

For each tag \(C\) with squarefree modulus \(d_C\), assign it its own infinite subset \(R_C\subset R\) of divergent reciprocal sum, pairwise disjoint across tags. To obtain these sets, take disjoint successive finite batches of prime reciprocal mass at least one and distribute infinitely many batches to each tag. For every \(\ell\in R_C\) take one activated rule: the tag residue modulo \(d_C\) and residue zero modulo \(\ell\), at modulus \(q=d_C\ell\). Treat each private prime as its own coordinate block. The rules have at most three blocks and distinct supports have at most the two common blocks. All moduli are distinct, squarefree, and can be put in increasing order. Infinite repetition of a tag through its private primes does not enlarge the antichain of distinct projected cylinders.

Inside a fixed tag the private tests cover Haar-almost everything by the finite CRT product and divergence. The activated integer union for that tag has density \(\mu(C)\): finite products give the lower bound and the periodic tag itself gives the upper bound. The same squeeze works for any finite collection of tags, even overlapping ones, by approximating their union with finite periodic original-rule unions. Across packets there is a uniform arithmetic bound: if \(B_j\) has modulus \(b_j\), every attached rule has \(b_j\mid q\) and is activated no earlier than \(b_j\). There are at most \(N/b_j\) hits of a single specified residue after activation \(b_j\) up to \(N\), even if the family attached to that packet is infinite. Thus the contribution of packets after \(J\) has normalized upper count at most \(\sum_{j>J}\mu(B_j)\), uniformly in \(N\). It follows that the density is the measure of the union of projected tags, at most \(\varepsilon\). The reciprocal original-rule sum is infinite already on any single tag.

In the empty-locus version with infinitely many packets, disjoint rectangles of arbitrarily large prefix depth with summable measure are obtained by following one infinite branch and choosing one small sibling rectangle at each of infinitely many levels. Width is at most one everywhere. This gives unbounded prime rank also in that case.

## 3. Carrier trimming is stable under approximation

Here is a positive criterion for the method. For every \(\eta>0\), retain a subfamily to which the higher-face stopping or localization theorem applies. Suppose all deleted rules are assigned to congruence carriers \(G\), with moduli \(b_G\), such that the old hit implies the carrier residue and \(b_G\mid q\) for every assigned rule of modulus \(q\). Require \(\sum_G1/b_G\le\eta\). Then the entire original family has natural density equal to its Haar union. The deleted Haar mass and the normalized deleted activated count at *every* cutoff are each at most \(\eta\); squeeze using the retained family's equality and let \(\eta\downarrow0\). This uses a divisorial activation certificate, not merely a small Haar error. The examples above satisfy it by retaining finitely many packets and charging the remaining packets to their \(B_j\).

The remaining issue for this approach is to find cheap activated carriers in classes where width is known only almost everywhere. Qualitative category information about the failure locus cannot substitute for the carrier bound, even for squarefree rules.
