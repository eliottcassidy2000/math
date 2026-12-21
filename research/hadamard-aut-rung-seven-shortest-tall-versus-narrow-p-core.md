# Same complete rung, different nilpotency: e=3, T=3 versus T=4

Let p≥5 and keep the same field and e=3. The first complete rung is seven at T=3 (the narrow tensor result) and T=4 ([Hardy's shortest-tall result](https://github.com/eliottcassidy2000/math/blob/21d1a77774443c354e5d104d36eafcb9e0107de9/research/hardy-shortest-tall-rotation-first-complete-rung-seven.md)). The first centerless rungs differ, five and six. Their endpoints also differ fundamentally.

Remove the common complete factors L=J×AGL₂(Z/p²). At T=3 the relative terminal is
    (Mat₃(k),+) ⋊ (((GL₃(k)×GL₃(k))/k×) ⋊ C₂),  k=F_p,
with the central scalar kernel in the left-right action and C₂ interchanging the two projective factors. Its p-core is just the elementary translations of order p^9: the projective linear quotient and the prime-to-p scalar and swap kernel have no normal p-subgroup.

At T=4 the relative terminal is AGL₃(k)×K(0) in Hardy's notation. The group K(0) has elementary normal subgroup N=S⊕M⊕Y of dimension 8+9+3=20 and quotient AGL₂(k)×AGL₃(k)×k×. Thus O_p(K(0)) is the inverse image of the two affine translation subgroups and has order p^25. The whole relative terminal therefore has p-core of order p^28. Here is its exact class, which does not require computing any further Aut.

Write F_v for the elementary lift 1+U_v of a translation in AGL₂(k), with U_v the upper-right 2-column. Choose lifts over Z/p²; they commute even when the chosen representatives have a carry, because upper-right matrices multiply to zero. Write E_c for a translation of the other affine factor; these commute and fix all F_v, act on M by the one-way transfer into S, and fix S,Y. The F_v act on S=sl₃(k) by conjugation, on each of the three standard affine columns of M by its affine action, and trivially on Y. Thus every commutator of p-core generators lands in N, and N is abelian.

Block S as (2+1)×(2+1); call its upper vectors U (dimension 2), its block-diagonal trace-zero subspace D (dimension 4), and its lower covectors C (dimension 2). The differences (Ad(F_v)−1) on C give D+U: their diagonal components are (v w,−w v), spanning D over all v,w, and the upper vectors also arise from the action on D. They have no lower component. The action on D produces U and on U is identity. The F_v differences on M give its six upper coordinates M_up, and vanish on M_up itself. Transfers from E_c on all of M land in D+U, and on M_up land in U. This gives
    γ₂(O_p K(0)) = (D⊕U) ⊕ M_up  (dimension 12);
    γ₃(O_p K(0)) = U               (dimension 2);
    γ₄(O_p K(0)) = 1.
In particular class 3 is exact, and adjoining the elementary p-core of AGL₃ does not change γ₂ or γ₃. This separates the endpoints even after the center height and the complete rung have become identical.

As an independent size check the tall/narrow terminal order ratio is
    p^19 |GL₂(k)| (p−1)^2 / 2 = p^20 (p−1)^4(p+1)/2.
The narrow terminal has an internal swap of its two projective factors; the tall terminal has the one-way transfer and an independent complete affine factor instead. Equal stopping time is not an isomorphism invariant of the terminal geometry.
