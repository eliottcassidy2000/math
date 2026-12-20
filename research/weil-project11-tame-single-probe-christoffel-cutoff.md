# Exact degree of one tame point probe: mechanical digit words

Let F_(p^g)^m retract to F_p^m under the full Frobenius clock, with p not dividing g. For any **surjective** prime-field-valued probe h of reduced total degree A on the unit-weight target, the least reduced degree of its pullback is
```
sum_(k=1)^g p^(g−k) (ceil(kA/g)−ceil((k−1)A/g)).
```
Add 1 for the strict cutoff. This includes every nonconstant binary probe for odd g. It is one named read, not a compatible retraction for a whole bank. In F32, products of three and eight named outputs cost degrees 26 and 57.

## Digit budget and cycle lemma

A Frobenius-invariant F_p-valued pullback has F_p coefficients constant on exponent orbits: compare f(x^p) and f(x)^p. Positive exponents rotate their g base-p digits, with zero separate. Every orbit restricts on the target to its support monomial with exponents reduced modulo p−1 in the positive convention, multiplied by the orbit length. This length divides g and is invertible in F_p. For a target exponent a_i in {1,...,p−1}, the digit sum of any compatible exponent is at least a_i and is congruent to it modulo p−1. Lower the digits to sum exactly a_i; the restriction is unchanged up to the invertible orbit length and no rotated degree rises. For target exponent zero the source exponent is zero.

For a monomial of total degree A_0, this reduces the cost to distributing A_0 tokens among g digit columns. Row sums are the target exponents, each at most p−1, so arbitrary nonnegative column totals of this sum are feasible. The degree is the largest cyclic base-p weighted sum of the column totals. Choose the rotation starting just after a minimum prefix sum of c_i−A_0/g. All its actual prefix sums are at least ceil(k A_0/g). Summation by parts with strictly decreasing weights p^(g−k) proves the lower bound. Conversely, the mechanical word c_k=ceil(k A_0/g)−ceil((k−1) A_0/g) has every rotated prefix sum at most ceil(k A_0/g), by the ceiling difference inequality. Thus it attains the bound, and equality forces that word up to rotation. The optimum increases with A_0.

Distinct target monomials use disjoint exponent-orbit classes. Add their chosen orbit sums with coefficients scaled by the inverse orbit lengths. This gives an invariant F_p-valued polynomial extending the probe at the claimed degree. By surjectivity, choose a target label with the required value on each unpinned source orbit, keeping the marked points. Thus the polynomial is attained by a set retraction, not merely a formal extension.

## A nonsurjective exception

On F9→F3 with the order-two clock, the sole probe h(y)=y² has image {0,1}. The digit lower bound is 4, but the point degree is 6. At degree below 6 the only possible nonconstant exponent orbits are (1,3) and (4). Matching h on F3 rules out the trace term and forces x⁴, which takes value 2 in F9. At degree 6 use x²+x⁶−x⁴. For x≠0 put w=x²: when w²=−1, w+w³=0 and the output is 1; at w=1 or −1 the outputs are 1 and 0. At zero it is zero. This binary-image polynomial agrees with h on F3; assigning each remaining orbit an appropriate target label realizes it. Surjectivity cannot just be deleted from the general theorem.

The [weighted binary orbit rule](https://github.com/eliottcassidy2000/absolute-shtuka/blob/baad9416b859452c9f925f9ae31b8816c24b435c/research/weil-project11-tame-f8-weighted-minimizers-and-single-probe.md) gives the starting clock minimization; [overlapping probes](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3b694db193b148f31f70c85ce572f14b04207cfb/research/hardy-project11-packed-point-partial-cutoff-and-hyperplane-barrier.md) explain why optimizing each read separately is insufficient; the [wild norm factor](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb6af2f1149013a1b139de285646688465beb0d2/research/euler-project11-mixed-clock-exact-wild-factor.md) applies to the separate wild portion. These are finite point maps, not integral descent.
