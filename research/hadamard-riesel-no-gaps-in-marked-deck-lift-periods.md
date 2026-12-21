# No gaps in the marked deck-lift period spectrum

Let D_d be the gluing quotient of the cyclic lattice Z[t]/(t^d-1) by the sum of its saturated individual cyclotomic lattices. Use two copies, as in the genus-two cyclic cover, with the marked seam map D_d² → (Z/d)² given by augmentation. Suppose d is odd. Put L=d if d has at least two distinct prime divisors, and L=d/p if d is a positive power of one prime p (L=1 if d=1).

**For each individual seam element y of order n, the exact periods of its lifts are precisely the divisors k of L that are multiples of n/rad(n).** This strengthens the minimum-period result to a gap-free spectrum on the same named fiber. It concerns the integral deck module, not prime covering.

## Exact stride coinvariants in one step

For g=gcd(k,d), impose t^k=1 in the cyclic lattice, obtaining R_g=Z[t]/(t^g-1). The saturated e-character lattice is generated as an ideal by (t^d−1)/Φ_e(t). If e does not divide g that polynomial is zero in R_g. Otherwise it reduces to (d/g)(t^g−1)/Φ_e(t), by the geometric series. Thus the stride coinvariants are exactly R_g/((d/g)S_g), with S_g the sum of the saturated character lattices. This gives more than an order: take the Smith entries of S_g in R_g, including unit entries, and multiply each by d/g. Directly relating the two clocks bypasses any choice of CRT basis.

By the prime-power recursion and finite kernel/cokernel equality this agrees with the [stride fixed-count law](https://github.com/eliottcassidy2000/math/blob/4901160b3cd87ffba0a33a377a69bc45397bffca/research/erdos-riesel-deck-stride-fixed-lift-spectrum.md). In detail, write d=p^a m with p∤m, c=gcd(k,m), b=min(v_p(k),a−1), and E_a(b)=Σ_{j=0}^{a−1} p^min(j,b). On each regular copy the p-primary fixed count is p^(c E_a(b)). By the [marked-image calculation](https://github.com/eliottcassidy2000/math/blob/93745683b951da6086bdd3df7048a76d54fe531d/research/euclid-riesel-deck-seam-minimal-lift-period.md), the image has p^(b+1) elements in each seam copy. Write F_y(k)=0 when n/rad(n)∤k. Otherwise
```
F_y(k) = ∏_{p^a||d} p^{2[c E_a(b)−(b+1)]}.
```
This counts lifts in this particular fiber whose period divides k. Exact period counts are Σ_{j|k} μ(k/j) F_y(j); dividing by k gives deck-orbit counts.

## Why the exact-period counts never vanish on the allowed divisors

The order of t on D_d² divides d. At a prime power it divides p^(a−1) by the recursion and attains it by its regular first mod-p layer (the trivial case included). For mixed d, reducing stride d to d/q for any q|d shrinks the fixed count on a p-primary block with p≠q: its multiplicity c drops by a factor q. So in this case the order is exactly d.

Fix an allowed k|L. Lifts of smaller period in its fixed set lie in the union of the fixed sets for k/q over primes q|k. Terms with F_y(k/q)=0 do not matter. In mixed order choose a prime p|d different from q. The loss in its exponent is 2[c−c/q]E_a(b)≥2(q−1); all other factors are monotone because they themselves count nonempty fixed fibers. In prime-power order q=p and 1≤b=v_p(k)≤a−1. Here E_a(b)−E_a(b−1)=(a−b)(p^b−p^(b−1)), so the exponent loss after allowing for the newly reachable seam values is at least 2(p−2). In both cases
```
F_y(k/q)/F_y(k) ≤ 3^(−2(q−2)).
```
The sum of this bound over all q≥3 is 1/8, less than one. Hence some lifts have exact period k. In fact at least 7/8 of the stride-fixed lifts have exact period k. For k=1 the claim holds without a union.

At d=45, each of the 225 seam elements reachable at stride 1 has 9 lifts of exact period 1 and 50,616 lifts of exact period 3 (16,872 orbits). Each other seam element has 50,625 lifts of exact period 3 (16,875 orbits). All six divisors of 45 occur for the first kind; exactly the four divisors 3, 9, 15, 45 occur for the second kind. The difference between 50,616 and 50,625 comes from subtracting the shorter period in the *same* fiber, not from a change of lattice or choice of target.