# Frobenius can carry ramified coordinates only transiently in a finite integral frame

The [all-arity denominator test](https://github.com/eliottcassidy2000/math/blob/d0aefb1171dde6a8703f42d76e68dc49b09c85fa/research/marked-multiplication-all-arity-denominator-slope-and-period.md) measures multiplication alone. This note separates that property from an actual Frobenius lift. It formalizes the difference between keeping the golden eigenline as an integral unit and making its ramified frame into a Frobenius-stable comparison.

## The eventual image is unramified

Let O be a unital Z_p-order in a finite étale Q_p-algebra A. A Frobenius lift here means a Z_p-algebra endomorphism φ of O satisfying φ(x)≡x^p modulo pO for every x. It extends to A. Set B=im(φ^m:A→A) for m sufficiently large that the image has stabilized and put O_B=O∩B. Then O_B is an order in B and φ restricts to an automorphism of B. The algebra automorphism has finite order (it permutes the finite set of geometric embeddings), so its inclusion φ(O_B)⊆O_B is equality. Also pO∩B=pO_B, hence its reduction on O_B/pO_B is Frobenius and is bijective. A finite F_p-algebra has bijective Frobenius only if it is reduced. Thus O_B is finite étale over Z_p: it is finite flat and its special fiber is étale, so the relative differentials vanish by Nakayama. In particular B is a product of unramified local fields and O_B is its maximal order.

Consequently if φ is to preserve every rational factor invertibly, the whole frame must be the unramified maximal order. For a ramified field no such Frobenius lift exists on **any** order, even though multiplication in its maximal order is integral at every arity. For the golden algebra at 5, Q_5(sqrt(5)) is ramified; the fact that the golden number is an integral unit cannot confer this Frobenius lift. Also, if O is maximal in a product, every primitive factor idempotent is already present and is fixed by Frobenius modulo p; the lift must fix those idempotents exactly. This excludes using a different factor to bypass the obstruction on a maximal frame.

## Arbitrarily long ramified transients with an exact marked price

Let K/Q_p be any ramified finite field extension. For r≥1, use A=Q_p×K^r and a descending integral conductor profile s_i≥1. In the order

    O_s = { (a,x_1,…,x_r) : a∈Z_p, x_i−a∈p^(s_i) O_K }

consider the unital shift φ(a,x_1,…,x_r)=(a,a,x_1,…,x_(r−1)). Then φ is a Frobenius lift on O_s **iff** s_(i−1)≥s_i+1 for every i≥2. The first coordinate of φ(x)−x^p is a−a^p∈p Z_p. In the i-th K coordinate, subtract this first coordinate; the result is

    (x_(i−1)−a) − (x_i^p−a^p),

where x_0=a. The second term is always in p^(s_i+1) O_K by the binomial expansion, including p=2. Membership in pO_s is therefore exactly the displayed depth condition; necessity follows by choosing a=0, x_i=0 and x_(i−1)=p^(s_(i−1)). This condition also ensures φ(O_s)⊆O_s. The cheapest profile in this named family is (r,r−1,…,1), and its conductor contributions sum to r(r+1)/2. (The Z_p-index exponent in the product maximal order is [K:Q_p] times this sum.) The rational shift has stabilization time exactly r and the eventual image is the diagonal copy of Q_p.

Thus a finite integral model can carry ramified coordinates for many steps, but only with a transient direction and a strictly descending precision ledger in this explicit family. This is a reconstruction diagnostic, not a claim that the Project Zeros scalar hypothesis provides a Frobenius lift, nor a general construction of absolute shtuki.
