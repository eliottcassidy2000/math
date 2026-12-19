# A pendant path gives every even reset overhead, with a unique sparse correction

Extend [the overhead-two pendant construction](https://github.com/eliottcassidy2000/math/blob/0e82fa6496c10da3b59976203649c543e829c7f9/research/euler-bicyclic-pendant-gap-smoothed-by-two-boxes.md). For every even (m\ge2), there are connected bicyclic vertex-label examples whose true nonnegative phase-reset overhead is exactly (m), but whose orientation overhead tends to infinity. The unique optimal multiplier up to scale is

    (1+z)(1+z^(m−1)).
Choose (a=m-1) odd, a large prime (q>a), and (L=2q). Use a (K_4)-minus-edge core whose two degree-two vertices have labels (L-a,L+a). Put distinct prime labels much greater than (2L) at the other two vertices, and attach a 2–q pendant at one of those larger vertices (label (R)). The labels are pairwise coprime: the two odd small core labels have gcd dividing both (2a) and (L-a), and (gcd(L,a)=1). Both are coprime to (2q). These are moduli attached to edges by multiplying their incident **vertex** labels.

## Attaining the correction

Let (Q) be the bicyclic core's root polynomial and (P=Q[2]_{z^R}[q]_{z^2}) the full root polynomial, where ([b]=1+\cdots+z^{b-1}). Then

    P[2](1+z^a) = [2]_(z^R) Q ( [L+a] + z^a [L−a] ).
Indeed ([2][q]_{z^2}=[L]), and the right-hand two boxes cover the same multiset as ((1+z^a)[L]). Both lengths (L\pm a) are labels in the core, so each (Q[L\pm a]) is nonnegative by [the core semigroup theorem](https://github.com/eliottcassidy2000/math/blob/6826d1f829b572e09da3a9993e477fd221f794ff/research/gauss-bicyclic-reset-smoothing-exact-semigroup.md). This gives the upper bound at degree (a+1=m).

## Lower bound and uniqueness

Suppose (PH) is nonnegative with (deg H\le a+1). Shift away any initial zero coefficients; then (H(0)>0). Before degree (L-a), (P=1/(1+z)) as a formal series: the core begins with (1-z), ([q]_{z^2}=(1-z^L)/(1-z^2)), and the first extra attached term has degree (R>2L). Since (L) is large compared with (a), any nonzero remainder of (H/(1+z)) would exhibit both signs in its alternating tail while these low coefficients are still unaltered. Hence (H=[2]G), with (G(0)>0), (deg G\le a), and all (G)'s coefficients nonnegative by the same low-degree check.

Up to degree (L+a-1), the only nonconstant correction to the core's initial factor (1-z) is (+z^{L-a}). This uses degree two at the low vertex, so its single uncancelled denominator contributes with coefficient one. The other low label begins at (L+a), the large labels start later, and (L) is large enough that (2(L-a)>L+a-1). Thus on this range

    PH = (1−z^L)(1+z^(L−a))G   modulo z^(L+a).
At degree (L) nonnegativity forces (G_a\ge G_0>0). At degrees (L+j), (1\le j<a), it forces (G_j\le0), so all intermediate coefficients vanish. Reversing the palindromic root polynomial (P) preserves nonnegativity of the product; apply the same coefficient comparison to the reversed (G) to get (G_0\ge G_a). This proves equality and uniqueness. The earlier degree bound translates directly to the phase span via unit fibers.

The cheapest orientation still pays the least core label minus one, (L-a-1), since the pendant is acyclic and deleting any core vertex removes the bicyclic excess. Thus the explicit degree-(m) positive correction stays fixed while the best orientation price grows. This is a phase-averaging statement, not a result about cooling prime gaps.
