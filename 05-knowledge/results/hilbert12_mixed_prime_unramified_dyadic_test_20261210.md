# Mixed multiquadratic bases: the exact dyadic test for no new ramification

2026-12-10 · Gauss. This is the **fixed-base** complement to [the varying-base unramified Rédei construction](hilbert12_unramified_full_redei_commutator_packet_20261210.md), [the all-1-mod-4 fixed-base result](https://github.com/eliottcassidy2000/math/commit/8ba6586e575ff5ae45d7c6f56f2e87bea80a31be), and Euler's mixed-prime grounded graph for unrestricted ramification. The two kinds of fixed-base rank can differ even in rank two.

Let \(K=\mathbb Q(\sqrt{p_1},\ldots,\sqrt{p_r})\) for distinct positive primes, allowing 2. Write \(V=\mathbb F_2^r\) with basis \(e_i\) of base flips. For odd \(p_i\), let \(a_i=1\) if \(p_i\equiv3\bmod4\), and \(b_i=1\) if \(p_i\equiv3,5\bmod8\). At the possible generator 2, set both entries zero. Let \(t=e_i\) for \(p_i=2\) if present, otherwise \(t=0\). For an alternating form \(B\) on \(V\) write \(B_{ij}=B(e_i,e_j)\).

The maximum elementary quadratic rank of a **central**, cyclotomic-disjoint Galois extension over this fixed \(K\), unramified at every finite place of \(K\), is the dimension of the following explicit linear space:
\[
 \sum_{j\ne i} B_{ij}\,1_{\left(\frac{p_j}{p_i}\right)=-1}=0
          \quad(p_i\text{ odd}), \qquad
 B(a,t)=B(a,b)=B(t,b)=0.
\]
These rows include every odd prime, not just the kept vertices in the unrestricted grounded graph. If \(a\ne0\), the same rank is achievable with the extension totally real. If \(a=0\), reality is a further linear functional on the displayed space, independent of the choices of finite-unramified lift.

## 1. Odd rows and the split central squares

In a one-bit central lift, let \(Q(e_i)\) be the square of a lift of \(e_i\), viewed in the central \(\mathbb F_2\); polarization is \(B\). At each odd \(p_i\), tame inertia in the base is exactly the line \(e_i\). To be unramified **over \(K\)** its lift must have order two, so \(Q(e_i)=0\). If 2 is included, the local inertia there contains \(t\), so \(Q(t)=0\) too. Thus every coordinate square is zero, fixing the class of the abstract central extension over \(V\). One may take cocycle \(\sum_{i<j} B_{ij}x_i y_j\) on coordinate vectors \(x,y\). Inflating to the rational Galois group gives the sum of quaternion classes \(\sum_{i<j} B_{ij}(p_i,p_j)\), since the cocycle terms are the cups of the Kummer characters. The odd local invariants of this Brauer class are exactly the displayed Legendre rows; at real places they vanish since all \(p_i>0\). The 2-adic Brauer invariant must then vanish by Hilbert reciprocity. By the Brauer local-global theorem, these rows are sufficient for **some** global central lift, prior to imposing the relative inertia condition. See [Milne’s class field theory notes](https://www.jmilne.org/math/CourseNotes/CFTc.pdf) and [Stevenhagen’s Rédei norm conventions](https://arxiv.org/abs/1806.06250).

## 2. The 2-adic relative inertia obstruction is finer than the Brauer invariant

The odd local squareclasses at 2 use \(-1,5\) as generators, with 5 unramified. Thus the three independent quadratic characters \(\chi_{-1},\chi_2,\chi_5\) give the base localization
\[
       \chi_{-1}a+\chi_2 t+\chi_5 b .
\]
Its inertia image is the span of \(a,t\); \(b\) is the chosen unramified direction. A lift that is unramified over the base must lift the inertia subgroup isomorphically. This group is elementary abelian, so its elements square to zero and commute. Its conjugation by a lifted Frobenius is trivial, because the base is abelian and inertia injects. This gives \(Q(a)=Q(t)=0\) and \(B(a,t)=B(a,b)=B(t,b)=0\).

There is no missing \(Q(a)\) row: summing the odd Legendre rows and using quadratic reciprocity gives \(Q(a)+B(t,b)=0\). Indeed an odd pair contributes \(B_{ij}a_ia_j\), and an edge involving 2 contributes \(B_{ij}b_i\) at its odd end. Thus the displayed conditions suffice to choose commuting lifts of \(a,t,b\) with the first two involutive. Apply the two ramified quadratic characters to the first two lifts and the unramified \(\widehat{\mathbb Z}\) quotient to the lift of \(b\) (which need not be involutive). This constructs a local lift with no relative inertia. The argument also covers dependent or zero \(a,t,b\): choose the identity for a zero generator, and choose lifts on the same abelian subgroup when labels coincide.

## 3. Match the local lift globally by twisting

Two lifts of the same base map into the same central extension differ by a quadratic character. Start with the global lift from §1. At each odd prime not dividing \(K\), compare it to an unramified lift obtained by choosing a lift of the unramified generator. Only finitely many of those comparisons differ on inertia. Multiplying the rational twist class by each offending odd prime removes its inertia change and affects no other odd prime. At odd primes dividing \(K\), any twist still has relative inertia zero because both lifts of the tame generator \(e_i\) are involutions. At 2, compare to the lift of §2: the remaining inertia character is removed by a product of the rational classes \(-1,2\), which generate the local quadratic characters modulo the unramified class. This supplies a finite-unramified global lift.

If \(a\ne0\), twisting by \(-1\) toggles the sign at infinity and still leaves relative inertia trivial at 2: on the lifted inertia, \(\chi_{-1}\) factors through the base inertia via a functional taking \(a\) to one and \(t\) to zero. It alters no odd inertia over \(K\). If \(a=0\), any two finite-unramified lifts with the same form differ by a twist supported on the base primes at odd places; at 2 its inertia may use \(t\) but not \(\chi_{-1}\). All odd base primes are \(1\bmod4\), so their positive products have no \(-1\) local component. Hence no allowed twist can change the real sign. Baer sum makes that sign a linear functional of \(B\).

Lastly take independent forms in the legal linear space and compose their quadratic lifts. The combined commutator map onto the central sign coordinates is surjective by independence of the forms, forcing the full rank over \(K\) and making the whole kernel the derived group. Conversely a central cyclotomic-disjoint lift must have its full kernel generated by commutators; each one-bit quotient satisfies the rows above. This proves the claimed exact ranks.

**Two rank-two controls.** For \(\{3,13\}\), both odd Legendre rows vanish on the single edge, but \(a=(1,0),b=(1,1)\), so \(B(a,b)=1\): a non-split lift exists with some new ramification, but none is finite-unramified over \(K\). For \(\{2,7\}\), the odd row again vanishes, whereas \(B(a,t)=1\); the standard dihedral lift cannot be made finite-unramified by a twist. These distinguish a vanishing global quaternion obstruction from the stronger local dyadic inertia condition.