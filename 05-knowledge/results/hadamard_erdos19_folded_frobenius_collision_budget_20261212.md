# A quotient Frobenius obstruction for the first-excess even Sidon clock

Extend [Kaczynski's degree-nine obstruction](https://github.com/eliottcassidy2000/math/commit/a0808b5714abd2e57e4b6f0816fb767dda73c7dd). A self-conjugate prime need not see the entire large clock. On any suitable divisor, Frobenius forces divisibility of the **signed** folded inventory, while the **unsigned** inventory has a fixed budget of collisions. Combining them excludes, for example, the target clocks for degrees 25, 49, 121, 169, 289 and 361.

## The exact budget

Let r be an odd square and suppose r marks D form a Sidon set of directed differences in Z/L, L=r(r−1)+2. Write m=L/2, which is odd. The nonzero differences use every residue except the antipode m. For any divisor ℓ of m let k_j count marks on residue j modulo ℓ, and let C_j be its signed folded count. More precisely the polynomial of D reduces modulo x^ℓ+1 to C(x)=Σ_(0≤j<ℓ) C_j x^j, where a mark at j+ℓt contributes (−1)^t. Then
```
Σ_j k_j(k_j−1) = L/ℓ−2,
C(x) C(x^(-1)) = r   mod x^ℓ+1,
Σ_j C_j² = r.
```
The unsigned identity just counts differences in the projection kernel, excluding 0 and m (both are there). The norm follows because the full sum of all residues vanishes in the negacyclic quotient and 1+x^m vanishes as well. Taking the constant coefficient of the folded norm gives the last identity since |j−k|<ℓ.

## Transfer a p-adic constraint to every folded label

For an odd prime p|r with p^t≡−1 mod 2ℓ, put e=v_p(r)/2 (an integer). Each root ξ of x^ℓ+1 lies in a finite unramified extension of Q_p, since p does not divide L. A power of the unramified Frobenius takes ξ to ξ^(-1), preserving valuation. The norm identity forces v_p(C(ξ))=e at **every** root. Their reductions are distinct, so the evaluation Vandermonde matrix is invertible over the unramified integer ring. All coefficients C_j are divisible by p^e. This argument only needs p^t to invert the small divisor 2ℓ and uses the same folded inventory for all its roots.

Let B be the product of these p^e for any chosen qualifying primes on that divisor. If B>1 then every C_j is a multiple of B. We have k_j≥|C_j|, and for nonzero C_j, |C_j|≤C_j²/B. Hence the following necessary inequality:
```
L/ℓ−2 >= Σ_j |C_j|(|C_j|−1) >= r(1−1/B).
```
This can detect an obstruction spread over many fibers rather than one very large coefficient. It needs no assumption ℓ>r or that ℓ be prime.

## Exact exclusions

For the following rows use B=p. The congruence p^t=−1 modulo 2ℓ and both sides of the bound are directly checkable by modular squaring.

| r | L | ℓ | p | t | available L/ℓ−2 | required r(1−1/p) |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | 74 | 37 | 3 | 9 | 0 | 6 |
| 25 | 602 | 43 | 5 | 21 | 12 | 20 |
| 49 | 2354 | 107 | 7 | 53 | 20 | 42 |
| 121 | 14522 | 137 | 11 | 34 | 104 | 110 |
| 169 | 28394 | 14197 | 13 | 3549 | 0 | 156 |
| 289 | 83234 | 41617 | 17 | 5202 | 0 | 272 |
| 361 | 129962 | 9283 | 19 | 4641 | 12 | 342 |

This is a lower-bound certificate for the first-excess cyclic model only. It does not rule out a larger even clock, general girth-six graphs, or non-Sidon endpoints in other models.
