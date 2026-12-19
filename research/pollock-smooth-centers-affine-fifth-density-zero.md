# Fixed-prime centers plus finitely many affine fifth terms cover density zero

[Euler's fixed-intercept obstruction](https://github.com/eliottcassidy2000/math/blob/d3c52c1e5b702b3546e7297a5efd580b47cd9118/research/euler-pollock-no-fixed-prime-center-bank.md) excludes every fixed set of center primes on a progression for four terms. [Gauss's variable fifth term](https://github.com/eliottcassidy2000/math/blob/0e2397683afa44f2dd2e2f96595638e30d88feac/research/gauss-pollock-five-distinct-values-near-linear-count.md#upgrade-the-full-norm-count-works-using-a-smaller-box) injects norm data at a dyadic center into actual five-term targets. The question here is what a finite menu of prescribed fifth positions can do on the original forbidden family, not what a genuinely free fifth index can do.

**Theorem.** Fix a finite set S of allowed primes for the replacement center b and a finite set of rational affine laws t=λa+μ for the fifth shifted index (use only integral positive t). On the original defect 24a−48 family, the number of a in [X,2X] which either solid law can repair by a positive 1:3 quartet at an S-smooth center plus that fifth summand is
```
O(X^(2/3) (1+log X)^|S|).
```
The constant may depend on the bank and menu. Thus for density-one many a neither solid target is repaired within these restrictions. Repeated summands are allowed, and t=1 also includes the omitted tetrahedral fifth term.

## Why the fifth menu still yields a cubic divisibility constraint

Three times the original tetrahedral and octahedral targets are H_T=112a³−72a²+140a and H_O=448a³−288a²+584a. Subtract the fifth term, scaled by 3, which is (t³−t)/2 or 2t³+t respectively. For either law the cubic coefficient can vanish only if λ³=224, which has no rational solution (the 7-adic valuation is 1). Hence each residual is eventually either negative, giving no positive packet, or positive and bounded below by a fixed positive multiple of a³.

In the latter case the geometric ceiling for the scaled quartet is O(b³), so b≥cX. Clear a fixed denominator to get a cubic F(a) in Z[a]. A valid quartet at center b forces b|F(a), since the scaled quartet before clearing denominators is a multiple of b. We may ignore positivity, parity and norm representability after extracting this necessary test.

## Count the smooth divisibility test without finding any centers

Let A≠0 be the leading coefficient of F. For a prime p and e≥1, put t_p=max(0,ceil((e−v_p(A))/3)). Every solution of p^e|F(a) is in at most three residue classes modulo p^(t_p). Indeed, if four such solutions were distinct modulo p^(t_p), interpolate F at them and read its leading coefficient. Every summand F(a_i)/∏_{j≠i}(a_i−a_j) has valuation at least e−3(t_p−1)>v_p(A), impossible. For t_p=0 the assertion is trivial.

If S is empty the only center is 1 and there is nothing to count. Otherwise an S-smooth b≥cX has a divisor M=∏p^e in [cX,cX·max S]: multiply its prime factors one at a time until crossing cX. This gives only O((1+log X)^|S|) possible exponent vectors. For each fixed vector, CRT puts all a satisfying M|F(a) in at most 3^|S| classes modulo ∏p^(t_p) ≫ M^(1/3) ≫ X^(1/3). Each class has O(X^(2/3)) representatives in [X,2X]. Sum over vectors and the finite menu. This is a bound on eligible centers a, not a density bound for unrestricted Pollock representations.

The polynomial interpolation step is the same marked-denominator issue as the [integral Newton comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd): the localization must preserve the leading coefficient while allowing three modular branches. Here the conclusion is a sparsity bound, not a uniform exclusion of every affine law at every center.
