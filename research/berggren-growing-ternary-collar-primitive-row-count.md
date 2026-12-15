# Uniform primitive-parent census at the growing ternary raw-height wall

The [sharp raw-height wall](https://github.com/eliottcassidy2000/math/blob/e63552e5ed649501079cab239d2d232199ff1206/research/berggren-ternary-collar-sharp-raw-height-wall.md) shows that a parent at ternary depth J needs Q at least c*·3^(4J) and bounds the raw candidates by O(sqrt(X)/3^J). The exact crossover depends on the discrete difference rows. Write H=X^(1/4), d=3^J (J≥1), R=H/d, and h=m−n. Let
```
f(x)=3−4x−8x³+12x⁴,
g(y)= y·length{x>0: f(x)≤y^(−4)}.
```
Count primitive opposite-parity pairs m>n>0 with d|h and Q(m,n)≤X, **before** asking for a squarefree value. Write N_J(X) for this count. A formula uniform through the opening of the wall is
```
N_J(X) = H ∑_(a≥1, a odd) [φ(3a)/(3a)]·g(a/R)
           + O(R log(2+R)).
```
Only a≤R/c*^(1/4) occur, so for R bounded this is an explicit finite-row profile with O(1) rounding error. In particular, for c*^(1/4)<R<3c*^(1/4), only h=d contributes and the profile is (2/3)H·g(1/R)+O(1). The next row opens at 3 rather than 2 because a primitive Pythagorean pair needs an **odd** difference.

When R→∞ the uniform asymptotic is
```
N_J(X) = C sqrt(X)/3^J + O(X^(1/4) log(2+X^(1/4)/3^J)),
C=(1/(4ζ(2)))∫₀^∞ dx/sqrt(f(x)) ≈ 0.211654.
```
Thus the coarse upper bound has the correct leading scale and an explicit constant for primitive parents whenever the collar is separated from the wall by a growing ratio. For (v_3(h)=J) exactly, the main term is 2C/3 times sqrt(X)/3^J, by subtraction of consecutive collars.

**Proof.** Put h=da. Since d is odd, opposite parity forces a odd. The range of n in this row is an interval of length H·g(a/R), from Q=h⁴f(n/h). Requiring gcd(n,h)=1 amounts to ordinary inclusion-exclusion on the prime divisors of 3a. The main term is the row length times φ(3a)/(3a); the error is O(τ(3a)). Summing τ(3a)≤2τ(a) over the O(R) rows gives the claimed row formula. Strictness at n=0 and closed endpoints in the range alter only the errors.

For the asymptotic, the signed divisor expansion gives
```
∑_(a≤T, a odd) φ(3a)/(3a)
 =(2/3)∑_(b≤T,(b,6)=1) μ(b)/b · (T/(2b)+O(1))
 = T/(2ζ(2))+O(log(2+T)).
```
Here ∑_(b,6)=1 μ(b)/b²= (1/ζ(2))/((1−1/4)(1−1/9)). The function g is bounded and has bounded variation on its compact support: the two endpoints of its intervals follow the algebraic boundary parametrized by y=f(x)^(−1/4), n/H=x f(x)^(−1/4). On each branch the latter ordinate has derivative with sign given by the polynomial 4f−x f′, so there are only finitely many monotone pieces. The branch at x→∞ has finite ordinate limit. Partial summation now gives the row sum with error O(log(2+R)). Finally, the (h/H,n/H) area is ∫₀^∞∫₀^{f(x)^(−1/4)} y dy dx, so ∫g = (1/2)∫₀^∞f(x)^(−1/2)dx.

Finite replay checked rowwise inclusion-exclusion against direct enumeration for 128 pairs (J,H), J=1,…,4 and H=5,10,…,160. The count is of pairs, not distinct represented twists. In particular this does not give a uniform squarefree sieve as J grows, or a raw-height wall for the squarefree part after an unbounded square factor is removed.
