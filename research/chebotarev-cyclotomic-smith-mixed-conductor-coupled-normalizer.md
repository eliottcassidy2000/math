# Mixed-conductor Smith factors with coupled normalizer symmetry

The [prime-power fixed-ledger theorem](https://github.com/eliottcassidy2000/math/blob/98d028175b0b34a4158d9721ad2a28a727869da5/research/hardy-chebotarev-cyclotomic-ledger-smith-and-normalizer-fixed.md) and the unrestricted mixed-order theorem extend together at each **odd** prime, even when the normalizer image is coupled between the conductor factors.

Let U≤(Z/m)× act by exponent multiplication, and U_f be its image mod f, with |U₁|=1. For an odd prime p, write m=p^k n, p∤n. For the integral evaluation map on U-invariants from Z[C_m] to the product of divisor cyclotomic integer rings, the local Smith exponent k−i occurs
```
Σ_(d|n) φ(d p^i)/|U_(d p^i)|,       i=0,…,k,
```
times, including exponent zero. For odd m this gives the entire Smith form by lining up the sorted primary lists. No assertion is made here for the p=2 wild fixed-map step.

## Why coupled symmetry does not add a Smith factor

Work over Z_p. Split the prime-to-p group algebra into its étale divisor factors, then split each factor into unramified local integer rings B. The source on such a factor is B[C_(p^k)]; the target is the corresponding product of B⊗Z_p[ζ_(p^i)]. An orbit of these local components under U is determined on invariants by one component with its stabilizer J. Its action on B is an unramified Galois image V with kernel K. The action on the p-primary cyclotomic coordinates remains the original exponent action; it can be correlated with the action on B.

For the top evaluation, first take K-invariants. Since K fixes B, the odd-prime-power fixed-top surjectivity theorem applies after flat extension by B; kernels of the finitely many differences defining invariants commute with this extension. Now take V-invariants of that surjection. This step is exact **even if p divides |V|**: the unramified extension B/B^V has a trace-one element c. Indeed its residue-field trace is onto, so lift a residue preimage of 1 and normalize by the resulting invariant unit. Given an invariant target and any preimage x, Σ_(v∈V) v(c x) is an invariant preimage. This uses the semilinear action and does not divide by |V|.

Thus the top fixed read surjects in each component orbit. Choose an additive integral section, eliminate the top rows, and apply the same multiplication-by-Φ argument as in the prime-power proof: the kernel at depth k is the lower block, and on its lower evaluations the top cyclotomic polynomial acts by p. The recursion keeps all of U reduced to the appropriate smaller conductor, not separate averages of its two projections. The rank of the unit block at depth i summed over B-orbits of conductor d is the rank of the fixed cyclotomic ring for conductor dp^i, namely φ(dp^i)/|U_(dp^i)|. Iterating gives the formula.

## A coupled check at order 45

Take U generated under CRT by (−1 mod 9, 2 mod 5), so it has order four, not the order-eight product of its projections. At p=3 the multiplicities for exponents 2,1,0 are 2,3,9. At p=5 those for 1,0 are 5,9. The integral Smith factors are therefore
```
1 (nine times), 15 (three times), 45 (twice).
```
Replacing U by the product of its projections changes already the rank and cannot be used as a substitute. The proof separates the two kinds of wild action: kernel symmetry on the ramified cyclotomic part, and semilinear descent on the unramified part. This is an integral ledger computation, not an assertion about actual zero multiplicities.