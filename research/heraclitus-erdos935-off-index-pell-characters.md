# Off-index Pell characters exclude the 16 and 512 dyadic rungs of the twice-prime rail

On the [remaining twice-prime rail of Erdős #935](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md), let (1+√2)^d=q_d+P_d√2 and require q_(4j)=p z², p odd prime. The existing [quartic test](https://github.com/eliottcassidy2000/math/blob/b0a634397c0bfe24088d94c2582d64d2a6644af3/research/littlewood-erdos935-pell-kernel-quartic-parity.md) uses a divisible index. Instead move **one index to either side**, retaining a very small character modulus.

**Off-index identity.** For even j≥2 and d=j±1, any such kernel prime satisfies
```
(q_d/p)=(q_d/17),   (P_d/p)=(P_d/17).
```
Parentheses are Legendre symbols. More generally the same argument uses q_(4r) instead of 17 for d=j±r>0, provided the tested coordinate is coprime to q_(4j); for the P coordinate use its odd part if necessary.

Put α=1+√2. Modulo q_d, α^d≡P_d√2, whose square is −(−1)^d by the Pell norm, so α^(4d)≡1. Modulo P_d the same fourth-power identity follows from α^d≡q_d and q_d²≡(−1)^d. In either odd coordinate modulus, q_(4j) is therefore congruent to q_(4r): use α^(4j)≡α^(±4r) and its inverse and divide by 2. At r=1 the remainder is q₄=17, and for even j, q_(4j)=T_j(17)≡±1 mod 17 by the Chebyshev recurrence at zero, so the necessary coprimality is automatic. The residue-order lemma gives p≡1 mod 16. For the odd part s of the tested coordinate, reciprocity now gives (s/p)=(p/s)=(q_(4j)/s)=(17/s)=(s/17); powers of 2 contribute +1 on both sides.

**Two finite exclusions passing the quartic test.**

| j | trial-division prime p | q_(4j) mod p² | q_(j+1) mod p | q_(j+1) mod 17 |
|---:|---:|---:|---:|---:|
|16|11777|35331000|5849|1|
|512|65537|1599168337|9218|1|

Each middle residue is nonzero and divisible by p, so p has valuation exactly one and must be the sole kernel prime if the candidate had prime kernel. Both primes give +1 under the earlier quartic test, but both left-side Euler symbols in this table are −1, against the required +1. Hence neither q₆₄ nor q₂₀₄₈ has prime squarefree kernel. The [first-apparition reduction](https://github.com/eliottcassidy2000/math/blob/b978a8c90e92ce98d91c0b4b8699b70d2f47c243/research/erdos935-twice-prime-pell-first-apparition-two-indices.md) says a dyadic rung d can have at most the base j=d and one lift j=dℓ, with ℓ the prime kernel of the base. These two rungs are thereby excluded entirely, not just at their bases.

**Exact replay.** To compute q_n mod m, exponentiate (1,1) to n using multiplication (a,b)(c,d)=(ac+2bd,ad+bc) modulo m and read the first coordinate. Check p by trial division through its square root, check each table entry by this multiplication, and verify q_(j+1)^((p−1)/2)≡−1 and 2^((p−1)/4)≡+1 modulo p. This tests explicit Pell values and a necessary character identity for this residual squareclass; it is not a blanket exclusion of dyadic rungs, a factoring algorithm, or a solution of the full problem.
