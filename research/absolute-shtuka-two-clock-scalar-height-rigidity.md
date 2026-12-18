# Independent Frobenius clocks still cannot share an uncorrected scalar height

This extends [the two-clocks suspension](./absolute-shtuka-two-frobenius-clocks-closed-section-obstruction.md), using the [atlas distinction between a marked lift and a projected invariant](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/archive-notes.md). It classifies scalar return charges in that finite model, not on a proposed global shtuka.

## Exact criterion

Take one marked orbit of each of two Frobenius permutations, with m and n marks, spacing a=log p and b=log q for distinct primes. Their product suspension is X=R/(ma Z) × R/(nb Z), with flow F_t translating both coordinates by t. Let S_p be the m vertical mark circles and S_q the n horizontal mark circles. Let h_i and k_j be prescribed real increments on the two local mark sets. A real cocycle C is continuous and satisfies C(s+t,x)=C(s,x)+C(t,F_s x). Require

    C(a,x)=h_i when the first coordinate is ia,
    C(b,x)=k_j when the second coordinate is jb,

irrespective of the unobserved coordinate. Such a cocycle exists if and only if there is a real d with h_i=d a for every i and k_j=d b for every j. In particular, equal mean rates are not sufficient. Two local cycles with charges (+1,-1) and (0,0), respectively, are already incompatible despite both cycle sums vanishing.

## Proof in the same marked frame

Put d=(sum_i h_i)/(ma) and choose a periodic discrete primitive u_{i+1}-u_i=h_i-da on the m marks. For x=F_t y, with y on S_p and 0≤t≤a, set

    B(x)=u_i+C(t,y)-dt

when y has mark i. At t=a the value is u_{i+1}; hence the definitions agree at the seam. Breaking time intervals at the seams and using the cocycle identity gives C(t,x)=dt+B(F_t x)-B(x), first for positive times, then all real times. In particular B|S_p is precisely u_i.

On S_q, iterate the b-return in blocks of n. The coboundary is bounded, so division by elapsed time forces (sum_j k_j)/(nb)=d. Pick the periodic primitive v_{j+1}-v_j=k_j-db. On S_q the function B-v is invariant under F_b. That return is minimal: its nth iterate on any one horizontal circle is translation by nb mod ma, irrational since log p/log q is irrational, and the return cycles through every horizontal circle. Continuity makes B-v constant throughout S_q. Consequently at the m×n intersections u_i=v_j+constant for all i,j. Both primitives are constant, proving necessity. The cocycle dt proves sufficiency. This uses neither a differentiable flow nor a differentiable cocycle.

## An exact replacement with only the required correction

For arbitrary local charges, let d_p and d_q be their own mean rates. Extend the periodic primitives u and v piecewise linearly to their individual circles, calling the resulting functions U and V. Write Δ_t for change under F_t. The two-coordinate cocycle

    (d_p t+Δ_t U, d_q t+Δ_t V)

has exactly the prescribed returns when read on the respective coordinate. Its sum H is one real height cocycle with named corrections: read H(a,x)−(d_q a+Δ_a V) at a p seam, and H(b,x)−(d_p b+Δ_b U) at a q seam. When mean rates coincide, use the common drift only once: take H=d t+Δ_t U+Δ_t V, and subtract just Δ_a V or Δ_b U at the appropriate seam. The corrections are genuine cocycles from the transverse chart, not a choice of zero point in a single frame. A constant shift of U or V changes nothing, and any drift-free scalar correction has absolute size at most the span of the corresponding primitive. This supplies an explicit uniform error bound controlled by the excursions of centered local partial sums, not by the number of returns.

The obstruction is the intersecting-mark version of the earlier gluing distinction: associative composition of returns does not imply that one scalar records both normalized local costs. A height theory using these clocks can keep the named transverse change, or prove that it vanishes in the specific arithmetic lift. This note does not supply the product inequality.
