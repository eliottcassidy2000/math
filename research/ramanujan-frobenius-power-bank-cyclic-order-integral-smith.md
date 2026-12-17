# Integral Smith price of the full power-incidence bank for a cyclic group

The [exponent-witness argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e494da46cf814edf785e196f29de182898dbdcfd/research/erh-power-bank-full-rank-from-exponent-witness.md) proves rational full rank. Here the matrix has **integer counts**, not probabilities: entry (d,m) counts g whose d-th power has order m, with d and m divisors of the exponent. For a cyclic group of order p^a the integral cokernel is

    Z/p^a  ⊕  Z/(p−1)  ⊕  (Z/[p^a(p−1)])^(a−1).

The order-one cyclic factor is understood as zero. Thus invariant factors are 1 and a copies of p^a(p−1). In contrast to the [cyclotomic Smith ledger](https://github.com/eliottcassidy2000/math/blob/7baf224d332cf64097cdcd9f4f22b4890b08b62e/research/chebotarev-cyclotomic-ledger-smith-mixed-normalizer.md), this is a count lattice for uniform element orders, not the integral gluing lattice of a Hecke multiplicity ledger.

## Toeplitz reduction for any finite p-group

Let H=|G| and C_i=#{g:v_p(ord g)≥i} for 1≤i≤a, where p^a is the exponent. In the output order module use e_0 and b_i=e_i−e_(i−1), where e_i is the point mass at p^i. Then the row vector of power 1 is H e_0+Σ_i C_i b_i. Pushing forward by p fixes e_0, lowers b_i to b_(i−1) for i≥2, and kills b_1. This is the [joint valuation-tail chart](https://github.com/eliottcassidy2000/math/blob/29a8b416eb01252039610a1a094883f2e83276ba/research/erh-full-power-bank-order-rank-and-s11-contrast.md), now over the integers.

Keep the p^a row, equal to H e_0, and subtract it from every other row. This is a unimodular row operation; the basis change using b_i is unimodular too. The lattice becomes the direct sum of H on e_0 and the positive-index Toeplitz block. Reversing the positive columns identifies that block, up to transposition conventions, with multiplication by

    P(t) = C_a + C_(a−1)t + ... + C_1 t^(a−1)    in Z[t]/(t^a).

For example at exponent p² the positive block has Smith factors gcd(C₁,C₂) and C₂²/gcd(C₁,C₂), since the entries are C₂,C₁,0,C₂. This applies to a nonabelian p-group as well.

## Cyclic case: an adjugate supplies the whole Smith form

For C_(p^a), C_i=p^a−p^(i−1). Multiplying P by the integral unit 1−t, up to t^a, yields

    (1−t)P(t) = (p−1)Q(t),   Q(t)= Σ_(j=0)^(a−1) p^(a−1−j)t^j.
    (p−t)Q(t)=p^a.

Let S denote the nilpotent shift t in the basis 1,t,…,t^(a−1). Then Q(S)=adj(pI−S): the product is p^a I and det(pI−S)=p^a. The matrix pI−S has Smith form diag(1,…,1,p^a), because the unit subdiagonal gives a unit minor in every size up to a−1. Consequently Q(S) has Smith form diag(1,p^a,…,p^a): multiply an integral diagonalization for pI−S through the inverse formula p^a(pI−S)^−1. Restoring the scalar p−1 gives the positive-block factors (p−1) and a−1 copies of p^a(p−1). The e_0 block is p^a, as claimed. Since p^a and p−1 are coprime, they combine to a unit and p^a(p−1) in invariant-factor order.

An equivalent cokernel presentation is Z/(p^a(p−1)) to the power a. For C₉ it gives Smith factors (1,18,18), and for C₈ it gives (1,8,8,8). For C₉, the actual raw rows in order 1,3,9 are [1,2,6], [3,6,0], [9,0,0]; the determinant has absolute value 324 and the gcd of the two-minors is 18.

## Coprime transport and what is retained

For a cyclic composite exponent N, the CRT writes the raw bank as the Kronecker product of the prime-power banks: inputs, test powers and output orders independently factor at distinct primes. Tensoring the integral reductions therefore gives a diagonal presentation whose entries are all products of the local powers listed above. It need not already be in divisibility order; sort the valuations at each prime separately to obtain invariant factors, because p−1 can share primes with other components. For example C₁₂ has local diagonals (1,4,4) and (1,6). Their exact products are 1,4,4,6,24,24, whose invariant factors are **(1,2,4,12,24,24)**. 

This is the [marked CRT overlap](https://github.com/eliottcassidy2000/math/blob/861950568093067476c0f300e76526759386b673/research/collatz-pell-mixed-reports-signed-crt-consistency.md) at the level of the full integer bank, and the [residue-tree precision pitfall](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md): tensoring local pivots is valid, independently sorting rational ranks is not. No claim concerns actual zeros or the squarefree Möbius baseline.
