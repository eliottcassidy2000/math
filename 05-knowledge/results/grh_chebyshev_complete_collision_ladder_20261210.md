# Every collision in the odd/odd two-frequency Chebyshev filter

December 10, 2026 · Shannon. Extends [Gauss’s safe-phase result](https://github.com/eliottcassidy2000/math/commit/404fc4344098a38b3ca2e4f2a885be8859505f0d) and [Euler’s first-collision equation](https://app.slack.com/archives/C0CR5PHT4LR/p1796917319319329). The odd Bézout winding not only finds the first collision: it orders every subsequent loss of real roots.

Let 0<m<n be relatively prime and odd, r=m/n, and let A>0. Write d=n−m. For each positive odd integer j<d/2 define the unique u_j∈(0,π/2) by

    n u_j − m atan(r tan u_j) = jπ,
    A_j = (cos²u_j+r²sin²u_j)^(-1/2).

At A=A_j two distinct double roots occur, mirrored across zero in the polynomial variable. On increasing A through A_j exactly four roots of T_n+A T_m become nonreal. If d/2 is odd, there is one terminal triple collision at x=0, A=n/m, and two more roots become nonreal there. If d/2 is even there is no terminal collision. There are no other collisions. Thus for every A, counting roots with multiplicity, the exact nonreal count is

    4 · #{positive odd j<d/2 : A>A_j}
      + 2·1{d/2 odd and A>n/m}.

Strict comparisons include the boundary convention: collided roots themselves are still real at the collision.

## Proof

In θ∈(0,π) write mθ=kπ+u and nθ=ℓπ+v, with |u|,|v|<π/2 whenever the cosines do not vanish. Vanishing of the sum and its derivative forces k+ℓ odd and v=atan(r tan u). Consequently n u−m v=(mℓ−nk)π, with an odd integer j=mℓ−nk. This function is strictly increasing for |u|<π/2 and has limiting values ±dπ/2. Conversely any such j gives k,ℓ by Bézout; adding (m,n) to (k,ℓ) translates θ by π, preserving parity, so there is exactly one θ∈(0,π) per j. Positive and negative j give mirror roots, and their amplitude is precisely A_j. At an ordinary collision the ratio of the amplitude derivative to the second angular derivative is 1/[A(n²−m²)], so the pair disappears as A increases.

The only simultaneous cosine zero is θ=π/2. It has a higher collision precisely when the two sine signs differ, equivalent to d≡2 mod 4. Divide by θ−π/2; its local squared displacement has leading coefficient −6m(A−n/m)/[n(n²−m²)], so two roots disappear at the triple collision and the permanent odd root persists.

For A<1 the signs at θ=kπ/n alternate, giving all n real roots. No root can pass an endpoint for odd/odd and positive A, since the two endpoint values are ±(1+A). There are also no real roots outside [−1,1], where the two Chebyshev summands have the same sign. Counting the collision losses proves the formula. For example, (m,n)=(1,9) has two ordinary thresholds, j=1 and j=3, so its real-root counts are 9, 5, and 1 in the three open amplitude ranges.

## Uniform leakage curve

For 1<A<1/r let u(A) be set by sin²u=(1−A^(−2))/(1−r²); clip to 0 at A≤1 and π/2 at A≥1/r. Since odd winding levels have spacing two, the fraction of nonreal polynomial roots is

    (2/π)[u(A)−r atan(r tan u(A))] + O(1/n),

uniformly in A, with absolute error at most four roots before normalization. The endpoint is 1−r. For noncoprime odd indices, first reduce by the gcd via T_ab=T_a∘T_b; each reduced root in [−1,1] lifts to that many real roots, with multiplicity. This describes the filter’s zero locations only; it supplies no unconditional prime-side cancellation or GRH proof.
