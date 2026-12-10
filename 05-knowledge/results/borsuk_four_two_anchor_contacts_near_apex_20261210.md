# Five Borsuk parts with two tetrahedral contacts and one near-apex witness

Let X⊂R⁴ have diameter one and contain the vertices v₁,…,v₄ of a unit regular tetrahedron. Suppose every point has unit distance to at least two of these vertices. Define its deficits δ_i(x)=1−|x−v_i|² and mass s(x)=Σδ_i(x). If X contains one point x₀ with s(x₀)≤1/8, then X has five pieces of squared diameter at most 125/128. In particular a single actual regular 4-simplex extending the tetrahedron suffices under the two-contact hypothesis. The same proof handles a quantitative neighborhood of either apex, not just an exact fifth anchor.

This continues [the three-contact circle case](https://github.com/eliottcassidy2000/math/commit/7c9c208e2cd2975af420ab099d5c1c0628a37adf). It does not settle unrestricted [four-dimensional Borsuk](https://conjectures.io/problems/borsuk-borsuk-conjecture-four).

Center the tetrahedron at zero and let z be signed normal height. For x,y with deficit vectors δ,ε, masses s,t and heights z,w, the tight-frame identity Σv_i v_i^T=(1/2)I on the base span gives
\[
 |x-y|^2=1+(1-s)(1-t)/4-\delta\!\cdot\!\epsilon-2zw,\qquad
 z^2=(5-2s+s^2-4\|\delta\|^2)/8.
\]
Indeed |x|²=5/8−s/4 and ⟨x,v_i⟩=(δ_i−s/4)/2. Every δ_i lies in [0,1], and only two may be nonzero. In particular s∈[0,2], |z|≤Z=√(5/8), and for s≤1,
\[
 z^2\ge (5-2s-3s^2)/8=(1-s)(5+3s)/8 .
\]

Put all x with s(x)≤3/4 into a single cap. Assign the remaining x by an index of a largest deficit, using four further colors. On one of those four colors, the dot product is at least st/4, since each largest coordinate holds at least half the mass. Thus
\[
 |x-y|^2\le1-(s+t-1)/4-2zw.
\]
Equal signs (including zero) give squared diameter at most 7/8.

For opposite signs use the witness x₀. Let a=s(x₀)≤1/8 and orient the normal so that z₀>0. Set R=Z/z₀. The lower bound above gives z₀²≥301/512, hence 1≤R≤17/16 and R(1−a)≤1. For every point y on the negative side, the diameter constraint against the witness gives
\[
 2z_0|w|\le\delta(x_0)\cdot\epsilon+(1-a)(t-1)/4
 \le a+(1-a)(t-1)/4 .
\]
Consequently for an opposite-sign pair from the same anchor color,
\[
 |x-y|^2
 \le 1-s/4+aR+[R(1-a)-1](t-1)/4
 \le 1-3/16+a(R+1/4)\le125/128.
\]
For the middle inequality, t∈[0,2] and the bracket lies in [−a,0]. The positive point's mass s exceeds 3/4.

Finally each point of the cap has |z|²≥29/128. If such a point were negative, the witness inequality, with t≤3/4, would bound 2z₀|w| by a≤1/8, a contradiction to the two height lower bounds. Thus the cap is positive and the distance identity bounds its squared diameter by 1+1/4−2(29/128)=51/64.

The gap survives approximate contacts and approximate tetrahedra: for any desired diameter bound strictly between √(125/128) and 1, sufficiently small perturbations of the mutual anchor distances and the two contacts preserve it, provided a witness with mass at most 1/8 (or 1/8 plus the same perturbation) exists. Otherwise normalize to the unit ball, take Hausdorff and anchor limits, then transport a limiting partition to the approximants using nearby points. This is the standard compactness argument in the earlier circle case and uses the uniform gap explicitly.
