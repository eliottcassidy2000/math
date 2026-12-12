# The Heisenberg commutator's whole integral Smith ladder

Extend [Riemann's two-move rank test](https://github.com/eliottcassidy2000/math/blob/e50eb58306b72d9c83c8e39f02fb567a2ec8d0fb/05-knowledge/results/riemann_heisenberg_tournament_first_order_sensitive_trace_20261212.md) from characteristic p to every integral precision. In the horizontal marked register at an odd prime p, let C=[T_Y,T_W]. For j≥1 write
```
 j−1 = q(p−1)+r,     0≤r<p−1.
```
The Smith list of C^j on the p²-vertex register consists of p zero entries and p copies of the list with p−1−r entries p^q and r entries p^(q+1). There are no other primes in its torsion. The central register has C=0. In particular the least j with C^j=0 modulo p^a on the horizontal register is **1+a(p−1)**, not ap.

## Proof

The two-move commutator is a permutation factor times P_Z−I (changing Z to its inverse has no effect). The factors commute because Z is central, and each power of the permutation factor is integrally invertible. The central shift permutes the p² horizontal vertices in p p-cycles. It is enough to compute the Smith list of (S−I)^j on a single p-cycle.

Identify the cycle lattice with R=Z[X]/(X^p−1), set t=X−1, and write Φ=Φ_p(1+t), so X^p−1=tΦ. The cokernel is
```
 Z[t]/(tΦ,t^j) = Z ⊕ t·Z[t]/(tΦ,t^j)
              ≅ Z ⊕ Z[t]/(Φ,t^(j−1)).
```
The free factor is evaluation at t=0; for the second factor divide every relation in the augmentation ideal by t. The second summand is Z[ζ_p]/(ζ_p−1)^(j−1). The quotients by successive powers of π=ζ_p−1 have size p: the residue field is F_p. Also p is a unit times π^(p−1), from p=∏_(h=1)^(p−1)(1−ζ_p^h); dividing each factor by 1−ζ_p gives an algebraic integer of norm 1, since ζ↦ζ^h permutes the conjugates. Equivalently Φ is Eisenstein and the same identity holds in the local lattice. Thus away from p the quotient is zero. Over Z_p, for the module M=Z_p[ζ_p]/π^(j−1), the cumulative length of M/p^aM is min(j−1,a(p−1)). Its increments are p−1 up to a=q, then r once, then zero. These increments uniquely give the q and q+1 Smith exponents stated above, with exponent zero counted as a unit Smith entry. Repeating across the p cycles proves the claim.

Over Q every j has rank p(p−1); over F_p the positive-rank part drops one p-sized level each time until zero. The integral answer says how that lost level returns in a deeper register: each block of p−1 additional compositions raises the entire Smith profile by one residue digit. This is a concrete ramified transport law for the marked matrices, not an identification of the full noncommuting register with one Frobenius.
