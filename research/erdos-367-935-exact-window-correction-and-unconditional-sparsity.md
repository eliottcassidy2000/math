# Erdős 367 and 935: exact window correction and an unconditional sparse exception bound

The linked [formal arguments](https://github.com/Foundation-0/math0/tree/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures) for the upper bounds use `FCAbc`. Below is the exact unconditional reduction between the two conjectures, and an elementary sparse-exceptions bound for 935(iii), not eventual exclusion.

Let I=[n,n+k), N=∏_(m∈I)m, S=∏_(m∈I)B₂(m), and write Q=B₂(N). For a prime p let c_p be the number of multiples of p in I and e_p the number of multiples of p². Then
```
Q/S = ∏_(p<k) p^j_p,
j_p = c_p−e_p  if c_p≥2, and 0 otherwise.
```
If at least two multiples occur, the pooled exponent is at least two and exactly the exponent-one contributions are missing from S. If only one occurs, pooling changes nothing. This gives a periodic correction modulo ∏_(p<k)p². Its **exact maximum** over starts is attained infinitely often and equals
```
C_k = ∏_(p<k) p^(ceil(k/p) − floor(ceil(k/p)/p)).
```
Indeed c_p≤ceil(k/p); among c_p consecutive quotients there are at least floor(c_p/p) multiples of p, and the function c−floor(c/p) is nondecreasing. Choose the start mod p to maximize c_p, then its lift mod p² to minimize e_p. CRT realizes all local maxima simultaneously. The maxima for k=2,…,9 are 1,2,18,36,900,900,44100,88200; direct enumeration of the first thousand starts at each width gives the same maxima. The standard estimates Σ_(p<k)log(p)/p=log k+O(1), Σ_(p<k)log(p)=O(k) and convergence of Σ log(p)/p² give log C_k=k log k+O(k). This is the sharp uniform correction; fixed-width equivalence does not imply a growing-width conjecture, although the correction itself is n^o(1) if k log k=o(log n).

It follows unconditionally that [367(i)](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/367.lean) and [935(i)](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/935.lean) are equivalent. In one direction absorb C_k into the n^ε margin; in the other use S≤Q for every n. The power in the linked argument still comes from the abc lower bound on the radical, not from this finite correction.

## Sparse exceptions to 935(iii) without abc

Fix k≥3 and δ>0. The number of n≤X for which Q≥δN is O_(k,δ,ε)(X^(2/5+ε)). If Q≥δN, then the product of a_j=(n+j)/B₂(n+j) is N/S≤C_k/δ, so all these squarefree cofactors belong to a finite bank. Write n+j=a_j b_j³ u_j² with b_j squarefree, using the standard square/cube split of a powerful number. Certainly this holds at j=0,1.

If either b_0 or b_1 exceeds Y, count that single position: for each allowed a, summing (X/(a b³))^(1/2) over b>Y gives O_(k,δ)(X^(1/2)Y^(-1/2)). If both are ≤Y, there are O_(k,δ)(Y²) marked coefficient pairs A,B where A=a_0 b_0³ and B=a_1 b_1³. The equation B v²−A u²=1 implies
```
(Bv)²−AB u²=B.
```
For nonsquare AB factor by principal ideals in the maximal order of Q(√AB): the positive element Bv+u√AB has norm B, and there are at most τ(B)² integral ideals of norm B by prime-ideal factorization. Each principal ideal has O(log X) relevant generators: the positive embeddings have polynomial size in X (discard A,B>X+1), their ratio is a positive unit, and the fundamental unit is uniformly bounded away from one. In the square case ordinary factor pairs give O(τ(B)). Therefore the small-core count is O(Y² X^ε). Balance at Y=X^(1/5).

Using that N/n^k tends to one gives this sparsity bound for every fixed threshold in 935(iii). It does not make the exceptional set finite. For the special powerful-product case there are considerably stronger determinant-method estimates, e.g. [Plymesser's preprint](https://hexagonmath.org/pdf/2611.00602v1#page=1); the point of the elementary argument here is its uniformity over every bounded cofactor in the exception problem. A further exact reformulation: 935(iii) for all k is equivalent to finiteness for every fixed triple of squarefree cofactors a_0,a_1,a_2 of consecutive integers a_j times a powerful number. Any violating sequence has a constant-cofactor subsequence by the finite bank argument; conversely any such infinite triple forces Q/N bounded below.
