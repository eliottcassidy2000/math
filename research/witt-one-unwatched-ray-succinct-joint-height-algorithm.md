# Joint Witt heights on one unwatched prime ray are decidable without enumerating the heights

**PROVED.** The [three-mark obstruction](https://github.com/eliottcassidy2000/math/blob/583df0d896da81e207c0f6a691f347037f8e99f0/research/mc3_hidden_ghost_joint_projection_and_three_mark_height_obstruction_20261215.md) rules out checking all pairs separately. The [two-mark infinite criterion](https://github.com/eliottcassidy2000/math/blob/82ac721616d7be734729de88ab63c6d628531876/research/witt-sparse-banks-exact-two-mark-guard.md) uses a different hypothesis: singleton candidates have become unique. Between them is a finite exact algorithm. It works with binary interval endpoints even when a mark has exponentially many candidate integers.

## Input

One unwatched prime ray with marks n_j=u p^(e_j), e_1<…<e_k and p not dividing u. The independent report constraints are x_j=r_j (mod M) with a **common** M coprime to p. This covers any finite bank of pure powers at other primes when all marks on the ray are invisible: the valuations at the other primes are constant along the ray. The [supplied tuple test](https://github.com/eliottcassidy2000/math/blob/10068d4f51f199996321bac12e013cf92f985ad8/research/witt-simultaneous-height-budgets-exact-marked-ray-criterion.md) adds only x_(j+1)=x_j (mod m_j), m_j=p^(e_j+1). Impose arbitrary integer intervals L_j<=x_j<=U_j. No assumptions on positivity of necklace coefficients.

## Backward interval algorithm

When k=1 just test the residue in the interval. Otherwise find the inverse C of M modulo m_(k-1). Write x_j=r_j+M t_j. Each t_j ranges over an ordinary integer interval by floor and ceiling division. Let y_j=t_j+C r_j and call its interval I_j. Then the conditions are exactly y_j=y_(j+1) (mod m_j). The shift works at every step because every m_j divides the largest modulus.

Put S_k=I_k mod m_(k-1). For j=k-1 down to 2, use
```
T_j = S_(j+1) ∩ (I_j mod m_j)
S_j = T_j mod m_(j-1).
```
Accept iff S_2 intersects I_1 mod m_1. Here projection keeps precisely the residues realized by at least one integer of the set. By induction S_j is precisely the set of predecessor residues extendible through j,...,k. To recover a witness, choose a first feasible residue, then at each j choose a residue of T_j lifting the preceding one (a sorted interval is intersected with one progression), and choose an actual integer in I_j with that residue. At the last mark do this directly in I_k. Undo the shifts and recover x_j. Neither the searches in the intervals nor the CRT steps enumerate any heights.

## Why the residue sets stay small

On Z/m, the reduction of an integer interval is an arc of consecutive residues or the whole circle. Projecting an arc to a divisor modulus has the same property and cannot increase the number of circular components of a union. Intersecting a union of c circular arcs with a single arc leaves at most c+1 components: boundaries can be added only at the two endpoints of that one arc. Thus every table has at most k circular components. Split wrapped arcs at zero, intersect two sorted lists, and after projection sort and merge intervals. This gives O(k² log(2k)) endpoint operations, each on integers of polynomial bit length in the displayed moduli and endpoints. Units and exact floor divisions are obtained by the Euclidean algorithm. This statement uses the bit lengths of the actual moduli, not the lengths of binary encodings of their exponents alone. It is equally possible to test a common absolute cap H by using [-H,H], and minimize H by binary search when an initial feasible lift supplies an upper cap. The result is not a polynomial algorithm for simultaneous multiple-ray constraints, positive MC3, factoring, or a PH collapse.

For the archived return at 7, the height-5 run keeps only x_3=-5 after requiring agreement with x_9 modulo 9. Its residue modulo 3 then rejects both x_1 candidates. At height 10 the pass returns a witness such as (10,-5,4). Even at huge H this run uses a bounded number of interval endpoints, not H records. An independent finite enumeration compared the suffix-residue recurrence with direct triple search in 101,555 cases (p=2,3,5; M=1,2,3,5,7,11 coprime to p; H=0 through 18; every three-residue packet). The asymptotic bound comes from the arc argument, not this enumeration.

### Archive transfer

The [two-fan frieze budget](https://github.com/eliottcassidy2000/math/blob/70a56b211e880b9d827df39ddb0b5dd21c1a3ea7/research/frieze_wedge_factoring_and_quadratic_polynomial_hierarchy.md) bounds a marked pair by an ordinary interval but adds a *product* condition. Here the relation is a congruence along a chain of nested moduli: that is exactly why interval projections are cheap. Substituting a factor-pair predicate breaks the arc proof. In [Project 11's released source](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M34862.lean#L32-L47), the explicit target and the chosen auxiliary form are different packets. The useful audit is whether actual auxiliary reads admit *one* chain of nested moduli and actual integral interval bounds. The algorithm neither constructs those bounds nor identifies a shtuka.
