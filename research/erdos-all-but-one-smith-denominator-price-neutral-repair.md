# Exactly when one new remainder repairs the Smith denominator without changing the price

Answer to the reverse question in the [all-but-one channel construction](https://github.com/eliottcassidy2000/math/blob/ebab6026fdf16896c94a99eba6443cc23923c79c/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md). For every D≥2 with 4 not dividing D there are squarefree thresholds with an exact reduced denominator D at the unique old optimum, which one additional actual remainder removes **without lowering the comparison exponent**. For D divisible by four the same repair is impossible on this all-but-one menu. This is an exact marked comparison LP statement, not an integer realization of the nearby sites.

## Fixed threshold: one candidate, and no other

Let n=D+1, r=∏p_i with distinct odd primes, and old remainders s_i=p_i at the shared site. Define C=(r+Σp_i)/D and B_i=L/(p_i−1), with L=lcm(p_i−1). Suppose the old primal and dual are strictly positive as in the narrow prime bank construction. In scaled primal units old masses are (Σ B_i)/D−B_i. The dual obligation prices are C−p_i.

For any new remainder s, let M be the set of obligations it misses (the p_i dividing s). Its reduced cost is zero exactly when
```
s = Σ_(i∈M) p_i + (1−|M|) C.
```
For |M|≥2 the right hand side is negative, since C>2 max p_i (the product of the other n−1 distinct odd primes exceeds 2D). For |M|=1 the remainder is the previously available p_i. For M empty the sole possible new remainder is s=C. Thus the price-neutral repair exists exactly when C is an integer in [1,r−1] relatively prime to r. A positive reduced-cost column cannot alter the optimum face; a negative one strictly decreases the old optimum, by introducing it with small mass and adjusting the strictly positive old variables via the inverse of J−I. There is no hidden alternative neutral column.

When s=C is admissible, its column is the all-ones vector. Replacing any column of J−I by it gives determinant ±1, since it is the sum of the old columns divided by D. There is also an explicitly nonnegative integral optimum: take b=max_i B_i, put mass b−B_i on old column i and mass Σ B_i−D b on the new column. These are nonnegative by the positivity of the old optimum and meet every original demand exactly.

At (5,7,11), C=204, L=60 and old masses are (1,11,19)/2. The same price is attained by (0,5,9) and one unit on the new all-obligation column. At (101,107,113,137) the old reduced denominator is 3 and the neutral residue is 55,767,875.

## Which arities admit the repair while retaining an exact old denominator?

If 4 divides D, n≡1 mod 4. For all odd p_i, writing t for the number congruent to 3 mod 4 gives
```
r + Σp_i ≡ (−1)^t + 1 + 2t ≡ 2 mod 4.
```
Thus C is not an integer regardless of the choice of primes.

For other D, prescribe reduced congruences so r+Σp_i≡0 mod D, while ΣB_i is nonzero modulo every prime divisor of D. The latter makes every old reduced denominator exactly D.

* For odd D, every p_i≡−1 modulo D works. The product is 1 and the sum is −1, and the normalized inverses of p_i−1 are all the same nonzero residue at each prime divisor of D, with n≡1.
* For D≡2 mod 4, impose p_i≡3 mod 4 on every entry. The numerator is even, every B_i is odd, and n is odd.
* For any odd ℓ>3 dividing this even D, take two exceptional residues 2,3 modulo ℓ and all others −1. Modulo ℓ the product is −6 and the sum is 6. The inverse sum of p_i−1 is 2, hence nonzero. Lift the residue 2 to the full ℓ-power dividing D from the equation r+Σp_i=0 there; its coefficient is −2 modulo ℓ, a unit.
* If 3 divides this even D, use three special residues congruent to 1 mod 3, and all other residues −1. Choose the first special residue 10 mod 27 (valuation 2 for p_i−1) and the other two 4 mod 9 (valuation 1). The one highest-valuation slot makes ΣB_i nonzero mod 3. If 9 divides D, the numerator is already zero mod 9: n≡1 mod 9, the product is 7 and the sum is 2. Vary one of the 4 mod 9 residues to solve the full 3-power equation; its coefficient is 2 mod 3.

Apply CRT to these prescriptions. By the [prime number theorem in fixed arithmetic progressions](https://kskedlaya.org/ant/chap-primes-in-ap.html), put n−1 primes in one sufficiently narrow relative band and one prime in a slightly higher disjoint band, with their mean strictly in between. They can be arbitrarily large and sufficiently close in relative size to make the old primal and dual strictly positive. Take the total width small enough that the only possible integer value of Σ_(j≠i) p_j / p_i is D, and the mean condition rules out exactly that value. As p_i>D, this proves p_i does not divide C. Large size also ensures 1≤C<r. Thus every D not divisible by four has genuine prime banks with an exact old Smith denominator and an admissible neutral repair. A finite replay checked 217 local congruence prescriptions for D≤200.
