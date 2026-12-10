# The local additive repair exponent is sharp for every cap

2026-12-10. Complements Kaczynski's finite-deletion theorem for #40/#158: if \(A\) has at most \(R\) unordered representations per sum, \(O_R(H^{\lceil(R+1)/2\rceil})\) deletions suffice to make every window of span \(H\) have ordered cap \(R\). That exponent is optimal for each fixed \(R\), even for infinite \(A\). This does not show sharpness at positive lower square-root density.

**Theorem.** Put \(k=\lceil(R+1)/2\rceil\). For all sufficiently large integers \(H\), there is an infinite set \(A\subset\mathbf N\) with unordered cap \(R\) such that no fewer than \(c_R H^k\) deletions can make every interval of span \(H\) have ordered cap \(R\). The finite portion exhibiting the required deletions may be placed in \([1,O_R(H^{2k+1})]\).

## Pack shapes, not just duplicate sums

Take normalized \(2k\)-point motifs \(P\) symmetric about their midpoint, of the form
\[
 P=\{0,a_1,\ldots,a_{k-1},\,S-a_{k-1},\ldots,S-a_1,S\},
 \quad H/2\le S\le H,\quad 1\le a_1<\cdots<a_{k-1}\le H/8.
\]
There are \(\asymp_R H^k\) candidates. Each fits a span-\(H\) window and has \(2k>R\) ordered representations at \(S\). Taken alone it still has unordered cap \(R\): fixed-sum pairs use disjoint vertices except for the possible single midpoint, giving at most \(k\le R\) pairs in a \(2k\)-point set.

Two motifs are incompatible if one has an \((R+1)\)-subset that is a translate of the reflection of an \((R+1)\)-subset of the other. The incompatibility graph has bounded degree depending only on \(R\).

* If \(R\) is odd, \(R+1=2k\), so an incompatible full motif must be the same up to translation and reflection. Normalization and symmetry already identify it.
* If \(R\) is even, \(R+1=2k-1\), so each tested subset omits one point. A given normalized shape of \(2k-1\) points has only \(O_R(1)\) symmetric completions by one point, up to translation: at least one complete reflected pair is already present (\(k\ge2\)), so its two endpoints determine a possible center from a bounded list. At that center the missing point, if any, is the reflection of the unique unmatched point. Normalize the resulting full set and repeat also for the reflected shape. There are only \(2k\) subsets to test per motif.

A greedy independent set therefore retains \(m\gg_R H^k\) distinct motifs. For \(R=2\), these are exactly scaled rectangle motifs \(\{0,a,b,a+b\}\); the two triple-gap shapes are the pairs \(\{a,b\}\) and \(\{a,b-a\}\), up to reflection. Avoiding overlap of those shapes is what allows quadratically many pairwise compatible rectangles.

## Isolate block pairs globally

Translate one retained motif into each block based at \(L b_i\), where \(L>2H+1\) and \(\{b_i\}\) is a Sidon set for unordered pairs including the diagonal. Every sum from two blocks lies in the interval \([L(b_i+b_j),L(b_i+b_j)+2H]\), and these intervals are disjoint for different unordered block pairs. Within a single block the unordered cap is \(R\). Between different blocks, \(R+1\) representations would give \(R+1\) distinct first and \(R+1\) distinct second endpoints, each reflected from the other across that sum. They would exhibit the forbidden common shape. So the entire finite set has unordered cap \(R\). Any repair must delete at least one point of each of the \(m\) disjoint motifs.

For the claimed size bound, choose a power of two \(q\) with \(m\le q<2m\) and a primitive element \(\theta\) of \(\mathbf F_{q^2}\). For \(a\in\mathbf F_q\), take the discrete-log representative \(b_a\in[0,q^2-2]\) of \(\theta+a\). Equality of two base sums implies
\((\theta+a)(\theta+b)=(\theta+c)(\theta+d)\).
The basis \(1,\theta\) over \(\mathbf F_q\) gives equality of sums and products, hence of the unordered pairs, even in characteristic two. This supplies the required \(m\) bases with \(b_i=O(m^2)\). Translate by a common positive amount if needed. For an infinite example adjoin one singleton block at a time with a base more than twice the previous maximum plus a fixed margin. All its new unordered block-pair sum intervals are disjoint from the old ones and from each other; a singleton's cross block cap is one. The old disjoint witnesses and the lower bound survive.

**Consequence for the density program.** A bound better than \(H^2\) at the two-representation boundary cannot be a universal deletion estimate based only on local motifs and the global cap. It must exploit where the motifs sit in a board that maintains lower square-root density, or avoid deleting each bad window separately by changing the target. The examples here are deliberately sparse, so they do not obstruct that direction.
