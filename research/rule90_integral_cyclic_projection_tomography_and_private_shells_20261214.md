# Integral cyclic tomography and private false shells on abelian clocks

The [terminal cyclic theorem](https://github.com/eliottcassidy2000/math/blob/6ed1967d72910a2384b1cccccd87fc3b7663f2e5/research/rule90_terminal_conductor_boundary_every_prime_filtered_precision_20261214.md) gives all-output-digit precision on cyclic p-power clocks. [Shannon's combined theorem](https://github.com/eliottcassidy2000/math/blob/88d0bb463798aaf8f1716fb7a684ab4ee90584ab/research/rule90_abelian_clock_peeling_trace_combined_zero_precision_20261214.md) gets the noncyclic bounds by peeling and tracing. Here is a quotient-only reconstruction giving the same upper bounds without cyclotomic valuations at the recombination step. It also supplies a sharp **private-quotient** obstruction and explicit false-precision witnesses not visible on any of the other cyclic quotients.

Fix an abelian p-group H of size p^t and exponent D=p^s, and a coefficient ring O unramified over Z_p. Use a requested output depth b≥1. For each cyclic subgroup C of the character group, let U_C be the group-ring pushforward to H/ann(C). A cyclic quotient of order p^j retains names of the cosets of ann(C); support counts without those names will not do.

## Reconstruct by exact-order character shells

For a marked h∈H let [U_C]_h denote the coefficient of its coset. Summing the Fourier inversion weights over a full cyclic C gives |C| times that coset coefficient, by ordinary finite orthogonality. The characters generating nontrivial C are exactly C minus C^p. These sets partition the nontrivial characters over all cyclic subgroups, even if the subgroups themselves intersect. Thus one has the following **integer** identity:
```
 p^t U_h = aug(U) + Σ_(cyclic C nontrivial) ( |C| [U_C]_h − |C^p| [U_(C^p)]_h ).
```
Consequently depth b+t−j at quotient size p^j, together with augmentation depth b+t, suffices to reconstruct b zero output digits on H. This law involves actual coefficients in the quotient lattice and a subtraction across each conductor boundary. There is no assumption that independent choices of finite quotient solutions glue.

Apply this to a retained zero-augmentation approximate solution sigma(U)=U^p mod p^r. Every cyclic quotient remains an approximate solution. The scalar augmentation is necessarily zero mod p^r. At order p^j the terminal cyclic theorem gives depth b+t−j from comparison precision p^j(b+t−j) at odd p and at the first binary clock; for binary j≥2 add p^j/2. These required precisions are nondecreasing with j. Thus r≥D(b+t−s) at odd p or s=1, and r≥D(b+t−s+1/2) for binary s≥2, suffices. This is an independent reduction to the cyclic terminal theorem, not a stronger claimed upper bound for the elementary cube.

## Each maximal cyclic quotient can carry a private digit

Choose a maximal cyclic subgroup C of the character group of size p^j, defined by a surjection χ:H→C_(p^j) and a primitive additive character on that target. Define the integer at position h by
```
 U_h = p^(b−1) f(χ(h)),
 f(z) = p−1   when z=0 mod p^j,
        −1    when z≠0 mod p^j but z=0 mod p^(j−1),
         0    otherwise.
```
This is the Ramanujan sum at conductor p^j divided by p^(j−1). Its Fourier transform equals L=p^(b+t−j) on the generators of C and is zero everywhere else. The quotient on C detects it with coefficient valuation exactly b+t−j−1; **every other cyclic quotient is identically zero**, since its character subgroup contains none of those generators. Also U is not divisible by p^b. Thus each maximal cyclic quotient is essential in the reconstruction test, and weakening just that quotient's prescribed depth by one loses an output digit, even if all other cyclic quotients are known with infinite precision. The sharp claim here is about the graded projection test, not the full nonlinear precision bound.

Maximality also means no character powers down to a generator of C, so sigma(U)=0 exactly. Because each nonzero Fourier value is the same L, U^p=L^(p−1)U. Its comparison residual therefore has exact coefficient valuation
```
 r_false = b−1 + (p−1)(b+t−j).
```
This gives a family of retained approximate lifts with a nonzero b-th output digit, supported on one maximal cyclic character shell. Choosing a shorter maximal subgroup creates longer false precision. In the elementary binary group of rank t, every such subgroup has j=1 and this gives false precision 2b+t−2. It recovers the lower witnesses at the sharp stopping digits 2b+1 on the Klein clock and 2b+2 on the cube, independently of [Euler's matching upper checks](https://github.com/eliottcassidy2000/abstract-structures/blob/9a96a638b624ac4029c4a0786cbbdbfb2c49491d/cards/marked-ray-escape/rule90-klein-and-cube-sharp-filtered-recognition.md). It is only a lower witness for higher elementary rank.

Checked the shell inversion on 186 marked coordinates and the private quotient and exact residual formulas on 138 shells across eight noncyclic groups over p=2,3,5. This is a finite integral comparison and a precisely located invisible digit; it does not produce global arithmetic descent or a Gilbreath prime bound.
