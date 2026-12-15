# One Witt ray with moving coprime moduli is NP-complete in binary

The [arc-splitting algorithm](https://github.com/eliottcassidy2000/math/commit/31247a8e4bb96c7bbfe8868fc7bf2f0666341e01) is polynomial in the sum of local splitting ratios. The general binary interval problem it treats is NP-complete, even on a single 2-ray with consecutive exponents. This result uses freely supplied, not necessarily nested, odd moduli. It does not establish hardness for moduli arising from an actual coherent finite return bank, whose odd local moduli are nested.

The input is a sequence of marks at lengths 1,2,4,... with constraints L_i≤x_i≤U_i, x_i≡r_i mod M_i (odd M_i), and x_(i+1)≡x_i mod 2^(i+1), using zero-based i. Endpoints and moduli are binary. A tuple is a polynomial-size certificate.

## Reduction from 3-SAT

Use one distinct odd prime p_j for each Boolean variable. They can be generated deterministically among the first polynomially many integers. Set P=∏p_j and choose a power of two Q>P. Use an initial unrestrictive segment of O(log Q) marks so that the first constrained mark's outgoing edge modulus is Q. Use one following mark per variable and one per clause; write B_i=2^(i+1) for the outgoing modulus at each constrained mark. A final mark uses interval [0,Q−1] and odd modulus 1.

In any joint solution let y be the value at the final mark. Telescoping the chain implies x_i≡y mod B_i at every earlier constrained mark. Conversely any choices satisfying these comparisons with y automatically satisfy the chain. At a constrained mark with interval [0,c B_i−1], the possibilities are exactly x_i=y+t B_i for 0≤t<c, since 0≤y<Q≤B_i. Thus an odd-modulus constraint on x_i permits precisely
```
y ≡ r_i − t B_i  mod M_i,   t=0,...,c−1.
```

For variable j take M_i=p_j, c=2 and r_i=B_i mod p_j. This says y≡0 or B_i mod p_j, two distinct values. They permanently name false and true at that variable, regardless of the different powers of two elsewhere.

Preprocess tautologies away and remove repeated literals in each clause. For a clause take M_i the product of its distinct variable primes. There is exactly one residue f_i mod M_i corresponding to its falsifying assignment, by CRT on the just-defined Boolean choices. Set c=M_i−1 and r_i=f_i−B_i mod M_i. Since B_i is invertible mod M_i, this leaves every residue allowed *except* f_i (the omitted t=M_i−1). Therefore a solution supplies a satisfying Boolean assignment. Conversely a satisfying assignment gives a CRT residue y in [0,P−1], which lies in the final interval and admits every local lift. Use x=y in the unconstrained prefix. This is an exact reduction with polynomial bit length; even a three-variable modulus has polynomial size, while the common lcm of the complete bank has exponentially many residues.

## Scope

This complements the [sparse exact two-mark theorem](https://github.com/eliottcassidy2000/math/blob/82ac721616d7be734729de88ab63c6d628531876/research/witt-sparse-banks-exact-two-mark-guard.md): in an infinitely separating bank the bounded witnesses are eventually forced; the finite moving-modulus problem instead has a shared choice y that can encode all Boolean variables. It also parallels the [marked frieze gcd transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/458f52ea27d27f6e8371b9407309e825eaf98dbf/abstract-concepts/wedge-frieze-cycle-return-gcd-certification.md). Every prime factor here is supplied by the reduction, so factoring is not the hard step. This does not analyze positive MC3 cycle division, establish PH noncollapse, or supply a field-chosen pivot bound for Project 11.
