# Complete local law for a prime-triple switch defect

Extend the [first prime switch](slack_seminar_prime_pollock_first_switch_20261209.md), the seminar's signed mod-5 count, and the [divided Pollock Jacobian at 3](adaptive_moore_pollock_fermat_jacobian_certificates_20261209.md). A prime is a local unit away from its own prime; the theorem model asks for six units at every prime, not for six globally prime numbers.

**Theorem.** Given an integer D, for each prime p independently there exist A,B in (Z_p^*)³ with
\[
 \Delta_1=0,\quad \Delta_2=D,\quad \Delta_3=0,\qquad
 \Delta_j=\sum B_i^j-\sum A_i^j,
\]
if and only if 48 divides D and D mod 5 belongs to {0,1,−1}. Equivalently the least global prime defect 96 is already sharp in this local model, and there are no more local-unit restrictions on the size classes beyond 2,3,5. Independence here permits six different local integers at each prime; the theorem is not a prime-value conjecture or a local-to-global theorem for prime triples.

## Necessity

Modulo 16, odd x satisfy x³−x≡x²−1. Modulo 3, unit squares are 1. Modulo 5, let A and B for this paragraph denote the changes in signed counts of ±1 and ±2 respectively. Then the equal sums and cubes give A+2B=A−2B=0. Both are divisible by 5 and have the same parity (the six entries have unit residues); also |A|+|B|≤6. Thus both are zero; the number of ±2 slots changes by 0 or ±2, giving Δ₂≡0,±1.

## The dyadic and high odd primes: a centered switch with equal first two radii

Let the first two radii be 1, and the last 2. Set x=z+d−k, y=z−d−k and use triples (x−1,y−1,z+2), (x+1,y+1,z−2). The needed identities follow from
\[
 2kz=d^2+k^2-1,\qquad D=-24k .
\]
For any p≠3 this defines k in Z_p for odd p, and in 2Z_2 at 2 under 16|D. The formula
\[
 d=1+kt,\qquad z=t+k(t^2+1)/2
\]
satisfies the identity even if k=0. At 2 choose t so z is odd: mod 2 take t=1 if 4|k, and t=0 otherwise. Then d is odd, x and y are even, and every endpoint is odd.

For p≥13 and unit k, allow d to vary freely: the six endpoints are quadratic polynomials of d with nonzero leading coefficient 1/(2k). At most twelve values mod p are forbidden. If instead p|k, the formula with t works since z≡t, x≡t+1, y≡t−1; at most six endpoint roots are forbidden.

## The odd small unramified moment maps

For p=5,7,11, take the following pairs of unit triples mod p. Each entry is written as a comma-separated triple. Rows for the opposite defect are obtained by switching source and target, so only one sign is listed.

| p | D mod p | A | B |
|---:|---:|---|---|
| 5 | 0 | 1,2,3 | 1,2,3 |
| 5 | 1 | 1,1,4 | 1,2,3 |
| 7 | 0 | 2,4,6 | 2,4,6 |
| 7 | 1 | 1,2,5 | 1,1,6 |
| 7 | 2 | 1,1,6 | 1,3,4 |
| 7 | 3 | 1,1,3 | 2,4,6 |
| 11 | 0 | 2,5,7 | 2,5,7 |
| 11 | 1 | 2,5,7 | 4,4,6 |
| 11 | 2 | 2,5,7 | 1,1,1 |
| 11 | 3 | 1,1,9 | 5,7,10 |
| 11 | 4 | 3,3,3 | 4,6,10 |
| 11 | 5 | 1,1,6 | 2,7,10 |

The congruences are direct. At least one side has three distinct entries. Holding the other side fixed, the Jacobian for rows (sum, square sum, cube sum) has columns (1,2x,3x²) and determinant 6 times a Vandermonde up to sign. It is invertible. Thus every D in the listed residue classes lifts to the prescribed exact three outputs over Z_p.

## At 3 the correct third observable is a divided one

Put n_i=ε_i+3t_i with ε=(1,1,−1) on both sides. Keep the three *divided* differences
\[
 (\Delta_1/3,\ \Delta_2/3,\ (\Delta_3-3\Delta_1)/27).
\]
They are polynomials in the six t's: on each side the one-variable terms are (t, 2εt+3t², εt²+t³), up to constants cancelling between sides. Modulo 3, corresponding columns are (1,2ε,2εt). If the two + columns have different t mod 3, the unit determinant follows because the − column differs in the second coordinate.

For D/3≡0, take both t triples (0,1,0). For D/3≡1 take (0,0,0)→(0,1,2), and for D/3≡2 take (0,0,0)→(0,2,1). In each case the first and third divided differences vanish mod 3, and the target side is nonsingular. Hensel lifts to the exact divided output (0,D/3,0). These yield the desired raw moments, with every entry a 3-adic unit.

This uses the same divided-moment idea as the joint five-solid atlas, but the relevant charts now use unit classes and the nonlinear third coordinate at 3. At 5 the actual obstruction is completely visible in the first digit; at 3 division is needed even though the final restriction is only divisibility by 3.
