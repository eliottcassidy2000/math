# A single cyclotomic block encodes every finite Horn closure

December 11, 2026. [Euler's independent-block construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797007940238249) uses one scalar block per clause. One scalar block suffices if it is allowed just one auxiliary prime, used as a depth tag. One auxiliary prime is also necessary in the worst case, even allowing arbitrary prime-power indices at the original primes.

## Construction

Let P be a finite original prime bank; its valid supports are the models of Horn clauses U_j → p_j, j=1,…,c, with U_j⊆P and p_j∈P outside U_j. Equivalently these are an intersection-closed family containing P. Take a fresh prime q, put L=c+1 and for a finite set W of primes write [W]=∏_{p∈W}p. Select cyclotomic indices
    q^L,
    q^j [W] for every W⊆U_j∪{p_j} other than W=U_j.
Let F be the product of the selected cyclotomic polynomials, each occurring once. The finite torsion of Z[X]/(F,X^m−1) vanishes exactly when
    v_q(m)≥L   and   {p∈P:p|m} satisfies all the given clauses.
Thus after projection onto the original bank, the good periods realize exactly the prescribed family. The construction is squarefree as a polynomial; the q-tagged indices are not squarefree integers.

## The local test and the readout

For a prime p, fix p-free b dividing m/p^e (e=v_p(m)), and let J_b={i≥0: bp^i is selected}. The difference between the mod-p cokernel dimension and the rational free rank, in this p-chain, divided by φ(b), is
    min(p^e, Σ_(i∈J_b) φ(p^i)) − Σ_(i∈J_b, i≤e) φ(p^i).
Indeed modulo p the factors Φ_(bp^i) reduce to Φ_b^φ(p^i), the p-free factors are separable and disjoint, and X^m−1 has multiplicity p^e there. This difference is positive exactly when some selected i>e and some missing i≤e occur. Summing over b gives the criterion for nonzero p-torsion, by the Smith identity relating finite p-torsion and dimension jump.

In the q-chain with b=1, level 0 is missing and level L is selected. This forces e≥L and exhausts all q-obstructions once attained. For any original p, either p|m and all its factor levels (0,1 only) are within the clock, or p is missing. In the missing case a bad p-chain is exactly a selected subset with p whose predecessor without p is unselected, at a q-level present in m. At layer j the only such hole is U_j, paired with U_j∪{p_j}. Potential targets in other layers cannot fill this hole because the q-label stays fixed when p is varied. At level L only the pure tag is present, so there is no original-prime hole. No other prime can cause torsion.

At periods with v_q(m)≥L, the original p-primary torsion is elementary, and its rank is
    Σ_(j: p_j=p, U_j⊆supp_P(m), p∉supp_P(m)) φ(q^j[U_j]).
To see the elementary assertion, p is absent at any violated target, so X^m−1 is étale over Z_p. On the primitive-b branch a selected Φ_(pb) contributes p times a unit, from the derivative ratio of Φ_b(X^p)/Φ_b(X) at a primitive b-th root. All unrelated factors are units. The unselected lower Φ_b supplies no zero on that branch; the result is exactly the residue ring of rank φ(b). This shows the weighted violated-clause ledger, not just a good/bad projection.

If squarefree *indices* are required, use r fresh primes with 2^r−r−1≥c instead. Tag each clause by a distinct marker subset of size at least two, select every pure marker singleton and leave the empty index unselected. The latter forces all markers; after that, the original-prime logic of disjoint layers is unchanged.

## Sharp zero-marker obstruction

Take P={a,b,c} with closed supports exactly ∅, {a,b}, and P. Suppose first that all selected indices are squarefree. Write f(U) for their selection bit on U⊆P. Since ∅ is good, no empty-antecedent rule fires. To exclude {a} one must have f({a})=0 and f({a,b})=1: firing the alternative rule a→c would also exclude the good support {a,b}. Thus f({a,c})=0. Symmetrically f({b})=0 and f({b,c})=0. There is then no rule capable of excluding {c}, a contradiction.

Allowing higher prime powers without an auxiliary prime does not help. Look only at squarefree m, including the full-bank squarefree period (which must be good). In a p-chain with squarefree p-free part b, a high selected level i≥2 forces both levels 0 and 1 selected under that full period. Such a high level therefore cannot create a missing-level rule for p at any squarefree period. A p-free part that is not squarefree can never activate at those periods. So restriction to squarefree periods is governed by the same selection-bit argument. One auxiliary prime is necessary for this closure family.

Finite combinatorial replay checked all 2,480 labeled closure systems on four variables: 548,672 combinations of an original support and a marker depth, using the exact missing-level chain test. The census of single squarefree-index blocks without tags gives 52 of 61 possible closures on three variables and 1,764 of 2,480 on four. The impossibility above is independent of the census.
