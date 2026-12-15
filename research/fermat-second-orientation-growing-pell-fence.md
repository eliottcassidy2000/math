# A growing Fermat offset fence from the Pell embedding

Let S=2^e, M=S². For positive integers A≥B with A²+B²=M²+1, the standard parameter pair is (M,1). For any other pair write h=M−A. There is an absolute, effectively computable c>0 such that
```
h ≥ c e/(log(2e))³.
```
In particular, for a hypothetical second Berggren address of F_n at n≥2, the offset satisfies h ≫ 2^n/n³, with an effective implied constant. This is an unbounded exclusion as the rung grows, unlike the [fixed wheel](./fermat-second-orientation-uniform-angular-exclusion.md). It does not prove that any second address exists. The bound is asymptotic; its effective constant is small and it does not replace the earlier explicit thresholds at ordinary indices.

## Turn the marked offset into a logarithmic budget

The identity is B²−2h S²=1−h². If h=1, it would give B²=2S², impossible. If D=2h is a square, q=√D is an integer and
```
h²−1=(qS−B)(qS+B) ≥ qS,
```
because B<qS. This yields h≥(√2 S)^(2/3), more than enough. We can therefore take h≥2, D nonsquare, and h≤e, since h>e already suffices.

Work in the real quadratic field K=Q(√D). Put γ=B+S√D and C=1−h²; the conjugate satisfies γ′=C/γ. Choose a norm-one fundamental positive unit ε>1 (square a fundamental unit if necessary) and write γ=α ε^t with 1≤α<ε. The reduced factor α is an algebraic integer and α′=C/α. In particular the logarithmic height of α is at most (log ε+log |C|)/2. Neither the primitive nature of (A,B) nor a favorable norm form for h±1 is needed for this estimate.

The regulator R=log ε satisfies R ≪ √h log(2h) with an effective constant. Indeed the field discriminant is at most 8h. In Dirichlet's quadratic class-number formula the class number is at least one and L(1,χ)≪log(2 disc K): sum through the conductor, then use the bound by the conductor on partial sums of the nonprincipal periodic character for the tail. Passing to a norm-one unit at most doubles the regulator. Also R is bounded below absolutely: ε+ε′ is an integer ≥3.

Now the nonzero linear form in multiplicative form is
```
Λ = (α/(2√D)) ε^t 2^(−e) − 1 = C/(2S√D γ).
```
Since γ≥S√D, this gives |Λ|≤h/(4S²). On the other hand γ<2S√D and h≤e give |t|≪ e. The three logarithmic height parameters for α/(2√D), ε and 2 are respectively O(R+log(2h)), O(R+1) and O(1). The same bounds cover their absolute real logarithms. Apply [Matveev's explicit theorem](https://www.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=314&wshow=paper) in the real degree-two form stated in [Bugeaud–Mignotte–Siksek, Theorem 9.4](https://arxiv.org/abs/math/0403046). If t=0, omit the trivial factor, with no worse bound. It gives
```
log |Λ| ≥ −C₁ h (log(2h))² log(2e)
```
with an absolute effective C₁. Combining the two estimates,
```
2e log 2 − log(h/4) ≤ C₁ h (log(2h))² log(2e).
```
For e≥2 and h≤e the left side is bounded below by a positive constant times e; replace log(2h) by log(2e) on the right. This proves the claim. Insert e=2^(n−2) for Fermat's ladder.

## Why having a square scale is not the same as having a dyadic one

On the matched [Collatz table spine](./fermat-neighbor-sieve-primitive-norm-survivors-and-rung-transport.md), choose h=26568=4·9²(9²+1), divisible by 24. There is an exact primitive seed at S=2308 and B=531359, with A=5300296 and gcd(A,B)=1. Here D=36²·41. The equation is the norm equation for B+36S√41, with fixed norm C=1−h². Multiply by powers of the positive unit 2049+320√41 (norm one). Take a power initially that is 1 in the finite unit group modulo 72(h²+1). The resulting orbit preserves 36-divisibility, evenness of S, and the seed's residues modulo h²+1. A prime dividing both A and B would have to divide h²+1: reduce S²≡h in the equation for B². Hence every sufficiently late orbit point is primitive and supplies a second address at hypotenuse S⁴+1, with the **same** offset h. The parameters are distinct from (S²,1) and have opposite parity.

But this offset is impossible on any Fermat rung n≥3: M≡1 mod 5 and h≡3 mod 5 give B²≡3 mod 5. This is an explicit two-direction Pell family for square scales, paired with an exact obstruction on the dyadic subfamily. It reinforces the distinction between the signed neighbor charts, global square rungs, and the required Fermat ladder.
