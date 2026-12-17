# Which Hecke zeros can a named Frobenius generator miss?

The [classwise hard-window transfer](https://github.com/eliottcassidy2000/math/blob/bd0df79a94419a08df62921cd4c1b2be06e31086/research/erh-nonsplit-chebotarev-hard-window-cyclic-hecke-band.md) and [cyclic witness calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0805420248dbc9d8f7f5dcd2747562b5fc4cec45/research/erh-frobenius-class-hard-window-cyclic-boundary-transfer.md) leave a finite, exact question for a leftward frequency band. Which shared zero multiplicities disappear after class projection? The answer is an integral cyclotomic divisibility test. Pooling all generators returns only a trace and can lose an obstruction that survives in every named chart.

## Divisor ledger

Let H=<g> have order m, E=L^H and z=|C_G(g)|. Set ζ=exp(2πi/m) and label the cyclic Hecke factors L_j by χ_j(g)=ζ^j. At a point s₀ with Re(s₀)>1/2 different from the pole at 1, put d_j=ord_(s₀) L_j and M(T)=Σ_(j=0)^(m−1) d_j T^j. The log Euler series for the class of g^a, for gcd(a,m)=1, has local logarithm coefficient

    r_a = M(ζ^(−a))/z.

The fixed field and z are unchanged when the chosen generator changes. The discarded higher-degree and prime-power terms in the cyclic ledger are holomorphic in this half-plane. To see why this coefficient is exact, locally write each L_j(s)=(s−s₀)^(d_j)U_j(s) with U_j nonzero and holomorphic. The weighted local branches of log U_j extend through s₀; the other term has monodromy 2πi r_a.

Because d_j are integers, the named local obstruction either vanishes for **every** generator or vanishes for none. It vanishes iff the cyclotomic polynomial Φ_m divides M in Z[T]. Proof: Φ_m is the minimal polynomial of every primitive m-th root, and since it is monic, a rational division has an integral quotient. The lattice of invisible marks has rank m−φ(m), with basis T^j Φ_m for 0≤j<m−φ(m). Indeed each residue class mod Φ_m has a representative of degree <φ(m), so the whole readout has free quotient of rank φ(m); the complex coefficients are not arbitrary independent real data.

If U is the image of N_G(H) in (Z/m)^×, conjugation permutes the cyclic Hecke factors and forces d_j=d_(uj) for u∈U. The observable rational vector space has dimension φ(m)/|U|: evaluation lands in Q(ζ)^U and is onto it after rational averaging of a coefficient preimage over U. Summing over distinct generator classes, rather than over each generator, just divides the trace by |U|. This normalizer collapse is exact, but it does not turn a nonzero cyclotomic coordinate into a nonzero rational trace.

## Reconciling all orders within one cyclic carrier

Use the *same* H and E, not a fresh fixed field at each power. The cyclic projection argument applies to any h=g^a in H, even if h does not generate H: each rational prime of its G-class has |C_G(h)|/|H| degree-one witnesses with relative Frobenius exactly h. Multiplying the marked log coefficient by |C_G(h)| therefore gives M(ζ^(−a)). For each divisor d of m choose just one h of order d; the precise algebraic read is the image of M modulo Φ_d (conjugating its root if necessary). All d together reconstruct the integer vector uniquely, by polynomial CRT over Q. Every order is necessary in the unrestricted ledger: if one order is omitted, the product of the other Φ_d gives a nonzero invisible integer difference of degree <m. Adding a sufficiently large common positive vector realizes that difference between nonnegative ledgers.

The span of all integer vectors in the product of the cyclotomic integer rings has finite index, not necessarily one. From the power bases the determinant is the full Vandermonde on all m roots divided by each within-order Vandermonde, so its magnitude is the product of the absolute pairwise cyclotomic resultants. For m=p^k this index is exactly

    p^((p^k−1)/(p−1)).

Indeed for i<j and α primitive of order p^i, every term of Φ_(p^j)(α) is 1, so that pair contributes p^φ(p^i). Summing over i<j gives Σ_(j=1)^k p^(j−1). At m=p the one missing compatibility is particularly concrete: the total d=M(1) and the named value M(ζ) must agree modulo (1−ζ), because both reduce to the sum of the coefficient digits mod p. This holds for any actual ledger and is sufficient for an integer ledger (the CRT index is p, and this congruence itself has index p). Positivity, of course, is a separate check. This explains why reconstructing over Q is weaker than accepting independently supplied integer reads.

## Prime powers and A5

For m=p^k, write Φ_m(T)=1+T^(p^(k−1))+⋯+T^((p−1)p^(k−1)). Cancellation is equivalent to d_j being constant on each fiber of reduction modulo p^(k−1); the quotient polynomial has degree <p^(k−1), so the fibers have disjoint columns. At prime order this simply says all d_j are equal.

Pooling instead tests the Ramanujan trace Σ_(gcd(a,m)=1) M(ζ^(−a)); at a prime power this is

    p^(k−1) [(p−1)d_0 − Σ_(t=1)^(p−1) d_(t p^(k−1))].

This follows by subtracting the sum over non-generators from the full geometric sum. **Only the zero fiber remains in the pooled read.** Vanishing of the pooled trace need not imply even that this fiber is constant, much less that all fibers are.

For a 5-cycle in A5, z=5 and U={±1}; write d_1=d_4=u and d_2=d_3=v. The two order-five class residues are

    (d_0 + ((√5−1)/2)u − ((√5+1)/2)v)/5,
    (d_0 + ((√5−1)/2)v − ((√5+1)/2)u)/5.

They vanish separately iff d_0=u=v. Their sum vanishes iff 2d_0=u+v. The nonnegative multiplicity ledger (d_0,u,v)=(1,0,2) cancels in the pooled chart but gives opposite nonzero residues ±√5/5 separately. This is a test ledger, not an assertion that such a shared zero occurs in an actual A5 field.

This extends the original [marked Frobenius share in M29208](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M29208.lean#L50-L58) by specifying exactly what the cyclic comparison forgets when it drops generator addresses. Like the [marked path jet comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md), data sufficient for an aggregate observable need not recover the individual marks. This calculation specifies a local band certificate, not an effective zero-free width, Artin holomorphy, Lean replay, or global shtuka descent.
