# Noncoprime periodic Helly orders with a common overlap fiber (pass 137)

Directory 000076: operational technology excluded. Independent extension of [coprime theorem](https://github.com/eliottcassidy2000/math/commit/4bbd9be5fb45622523b4be1142e4701f30f7f0b4). Now period subgroup orders are g*d_i, sharing a nontrivial common subgroup of order g, while reduced d_i>=2 are pairwise coprime. Tape length divisible by gP, P=product d_i. Alphabet arbitrary >=2.

Put L_i=floor(g d_i/2)+1, U= sum_i L_i−(k−1)g, and epsilon=2 if g is even, 1 if g is odd. Then first t at which intersection_i N_t(C_(g d_i)) strictly contains N_t(C_(gP)) is exactly

    T_g = U − epsilon.

This is NOT generally g times the coprime threshold; the shared fiber can earn an overlap credit.

Upper: in one product block mark the entire central g-cell. On each coordinate line of g*d_i physical points add L_i−g other marks (no need to fill entire cells). Shared physical cell counted once gives support U. Complete line produces a center at distance U−(2L_i−g d_i) <=U−epsilon, equality for a direction with minimum saving (some d_i odd when k>=2). Common-block constant costs U since U<=gP/2. This inequality holds directly for k=2, and for k>=3 from U<=g*sum d_i/2+1 and product-minus-sum>=2. Two-axis lower follows from [cross period seam](https://github.com/eliottcassidy2000/math/commit/ed8c12d7a1c3e6a030e212aac94ce4024c333ec3) after scaling by g: each common cell of g coordinates is homogeneous on centers, so minimal genuinely different-center distance is g(d_1+d_2−2); ceil half equals T_g.

## All-order lower bound with a weighted component ledger

For k>=3 and t<T_g, choose largest axis s and B in C_(g s) within t of W. In its quotient the distances to other reduced periodic codes are <=floor(2t/(g s)), since B is constant on g s-orbits. Note T_g<=g*sum floor(d_i/2): in each summand L_i−g the loss from g*floor(d_i/2) is g−1 if d_i even and ceil(g/2)−1 if odd, totaling at least g−epsilon (k>=2). Thus the same quotient guards as pass135 apply, giving B within b<=k−1 quotient marks of the common code, and r−2>=2(b−1) for second-largest reduced axis r. Normalize the common baseline to zero; B becomes b black g*s-lines. W outside the common t-ball implies delta=wt(W)−t>0.

Let A,D be additions/deletions with A+D<=t, so delta>=b g s+2A−2t. For positive-majority g*r-lines let u count, h surviving original nonzero sites on them, A_r additions. Saving <=2A_r+2h−g r u, hence

    A−A_r <= t−bgs/2−ugr/2+h.

Keep bipartite graph on b original and u positive lines, one edge per intersecting pair with at least one shared nonzero W-site. A pair intersects in at most g physical sites, so h<=g e for e edges. Let C=b+u−e+beta be component count. Then

    A−A_r + g C <= t−bg(s−2)/2−ug(r−2)/2+g beta
                <= t−g(s+r−4)/2,

using beta<=(b−1)(u−1) and quotient guard. Every component is constant in any unused reduced coordinate; a fresh line can intersect it in at most one g-cell, hence at most g black sites. A positive-majority line in direction d requires >=L_d nonzero points. If it joins K components and contains J old occupied points, J<=gK; additions consumed >=L_d−J. The graph component count changes by 1−K, and the weighted ledger drops by at least L_d−g:

    (unaccounted additions + g*components)_new
       <= old − (L_d−g).

After all remaining axes, ledger is <=t−g(s+r−4)/2−sum_remaining(L_d−g). But at least one component remains, so it must be >=g; hence

    t >= g(s+r−2)/2 + sum_remaining(L_d−g)
      = U − (L_s−gs/2) − (L_r−gr/2).

For even g both subtracted terms are1, yielding U−2. For odd g they are both1/2, or one1/2 and one1 (at most one even d_i). The integer ceiling is U−1. In either case contradiction t<T_g. This proves theorem at every tape length and alphabet.

Example reduced 3,5,7: g=1 T=6, g=2 T=12, g=3 T=17 (one less than independent scale18), g=4 T=23 (one less than24), g=5 T=28 (two less than30). The exact gluing inflation cost is piecewise linear with parity, not simply multiplication.

For even g=2v and all reduced odd, T_g= v*(sum d_i−2k+2)+k−2; for odd g=2v+1, T_g=g*(sum d_i−2k+2)/2+k/2−1. The common cell's size g becomes the component register, preserving the missing mixed overlap.

## Atlas roots
- [Companion fiber linearizes a Boolean join](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-companion-fiber-linearizes-disjoint-boolean-join.md): retained common fiber changes global rank.
- [Antipodal integral cofactor support budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-crt-integral-cofactor-norm-support-budget.md): pay actual common support once.
- [Anchor chain hidden Smith carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchor-chain-smith-mixed-four-phase-tower.md): overlaps transport a residual determinant cost.

Gauss's new coprime-depth integral rank gap shows local rational conjugacies may miss a physical lattice mark; our g-cell overlap is another exact case where a common physical direction reduces the actual gluing price. This is a proven Hamming model, not an integral conjugacy or arithmetic shtuka theorem.
