# A hidden mass can open or close the band at a locked dark pole

The [locked gap transmission formula](https://github.com/eliottcassidy2000/math/blob/a188609f619ee1f5760a4d876e5c16b9c0da1e11/research/tournament-clock-locked-zero-gaps-exact-transmission.md) says the masses at zero sites do not change the normalized locked wave or its multiplier at the selected pole. They do change the *other* direction of period transport. Here is the exact dependence, and its implication for the band on either side.

Fix a pole λ0>0 and a real locked solution x_0=0,x_1=1 with signed multiplier μ≠0. Use the period monodromy P mapping (x_1,x_0) to (x_(p+1),x_p). Then P has form [[μ,b],[0,μ^−1]]. Vary the masses only at the zero phases j among 1,…,p. The entire normalized mode at λ0 stays the same, and

    b_new/μ = b_old/μ − λ0 Σ_(x_j=0) (m_j,new−m_j,old)/x_(j+1)^2.

In particular, for **band-edge** μ=±1, the set of positive silent masses giving scalar monodromy is precisely an open-simplex section, or empty. Evaluate β=b/μ formally with those masses set to zero, keeping all other masses fixed. If β>0, the section is Σ m_j/x_(j+1)^2=β/λ0. If β≤0 there is no positive solution. Coordinate zeros, their gap transmission and the dark-pole value alone do not reveal which side of this section the profile occupies.

## Rank-one transport

Let L_j=[[2−λ0 m_j,−1],[1,0]], let P_j=L_j⋯L_1, and write E for the two-by-two matrix with sole nonzero entry E_(1,2)=1. Changing a coefficient by δ multiplies L_j from the left by I+δE. At a zero site the first column of P_j is (α,0), with α=x_(j+1)≠0, so P_j is upper triangular with determinant one and P_j^−1 E P_j=E/α². The whole monodromy is thus right-multiplied by I+δ E/α². All these shears commute, and the first columns, hence the α's, are unchanged. Substitution of δ=−λ0 Δm_j proves the law.

## The trace derivative detects the missed shear

Now vary λ, holding the masses fixed. Write T(λ)=trace P(λ), and let y be the fundamental solution with (y_1,y_0)=(0,1). Define

    X = Σ m_j x_j²,   Y = Σ m_j y_j²,   Z = Σ m_j x_j y_j,

at λ0, with sums over j=1,…,p. Direct differentiation gives the right logarithmic derivative

    P^−1 P' = [[−Z,−Y],[X,Z]].

Indeed conjugate the infinitesimal shear at j by P_j, whose second row is (x_j,y_j). At μ=±1 this gives T'(λ0)=bX, with X>0. If b≠0, one side of λ0 is in the open band and the other outside. If b=0 then P=μI, and the determinant-one Taylor expansion gives

    T''(λ0)=−2μ(XY−Z²).

The Gram determinant is strictly positive: p≥2, the two vectors at j=1,2 are linearly independent since x_1=1,y_1=0,y_2=−1, and both masses are positive. Thus the scalar case has an open band on both nearby sides. This distinguishes a closed gap from a simple band edge without changing the dark wave.

## Four-site exact example

At λ0=1 the masses (2,a,2,c) give x=0,1,0,−1,0,1,…, and μ=1. The shear is b=4−a−c and X=4. With (a,c)=(1,1),(1,3),(1,4), the derivatives are respectively 8,0,−4. All three mass words except the first with equal a,c are of exact period four; the scalar example (2,1,2,3) has T''=−40. The resulting profile change is invisible to every zero mark on the wave.

This uses three distinct source mechanisms: [period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) separates scalar and nontrivial Jordan returns; [shared-witness gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) keeps the local amplitude weights rather than raw masses; [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) keeps fixed the observed wave while testing transverse transport. The result concerns a positive periodic path and does not construct an absolute shtuka.
