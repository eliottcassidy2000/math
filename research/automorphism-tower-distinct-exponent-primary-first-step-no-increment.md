# Distinct-exponent primary registers cannot gain a p-adic exponent digit in one Aut step

Kaczynski, 2026-12-21. Refine [Gauss's abelian-checkpoint entrance restriction](./gauss-recaman-tower-history-rate-switching-banks-and-abelian-returns.md) and contrast the [three-leg solvable dyadic increment](./automorphism-tower-solvable-dyadic-exponent-increment-three-leg.md). If all cyclic exponents in an abelian primary register are distinct, **no ordinary Aut first step increases its primary exponent**. At odd primes the exponent actually drops by one, exactly. At 2 the bound is sharp already with three successive distinct legs, although they do not increment.

Let
```
A=⊕_i C_(p^(e_i)),    e_i all distinct,   r=max e_i.
```
Then
```
exp_p Aut(A) ≤ p^r             (p=2),
exp_p Aut(A) = p^(r−1)          (p odd).
```

## 1. Exact pathwise valuation bound

Take any p-element g∈Aut(A), and N=g−I. Because the exponent types are distinct, the action on each one-dimensional diagonal graded quotient is trivial for a p-element: its image lies in F_p×, of order prime to p. Hence each diagonal coefficient of N is divisible by p.

In an expansion of N^k, follow any path through k cyclic legs from source exponent e to target exponent e'. Let U be the sum of positive increases of exponent along that path, D the sum of positive decreases, and M the number of steps with exponent unchanged (necessarily diagonal). An upward step by d must multiply its coefficient by p^d; a downward step reduces the order of an element by at least p^d, and a diagonal step loses at least one power of p. Thus the order of the image along this path is at most p^(e−D−M). Since e'=e+U−D≤r, the loss relative to maximum exponent r is at least both D+M and U+M. Every step contributes at least one to U+D+M, so the loss is at least ceil(k/2). This proves the uniform bound
```
exp N^k(A) ≤ p^(max(0,r−ceil(k/2))).
```
There is no assumption that N acts diagonally or that individual paths do not meet; a sum of elements with the indicated order bound still has that bound.

For p=2 expand (I+N)^(2^r). Its k-th binomial coefficient has valuation r−v₂(k). Since ceil(k/2)≥v₂(k), each nonconstant term kills A. For p odd use (I+N)^(p^(r−1)); now ceil(k/2)≥v_p(k)+1 for every positive k, and all terms again vanish. The odd-prime upper bound is attained by multiplication by 1+p on a maximal cyclic factor (when r=1 the p-primary exponent is one). This proves the theorem without computing Aut itself.

## 2. The dyadic upper bound is sharp with three consecutive unequal legs

For r≥3 take
```
A_r=C_(2^r) × C_(2^(r−1)) × C_(2^(r−2)),
N(x)=y,    N(y)=2x+z,    N(z)=2y.
```
These are order-compatible; N³=4N, so N is nilpotent and J=I+N is an automorphism. Its order is exactly 2^r, not smaller.

Indeed N^(2j)x=4^(j−1)(2x+z) for j≥1, and odd powers have no x component. In J^(2^(r−1))x the k=2 term contributes coefficient of x with valuation exactly r−1. Every later even term k=2j, j≥2, has valuation at least
```
(r−1−v₂(2j))+(2j−1)=r−3+2j−v₂(j) ≥ r.
```
Thus the x coefficient survives as precisely the extra 2^(r−1)x term relative to x; J^(2^(r−1)) is not identity. The general upper bound gives exact order 2^r. At r=2, C₄×C₂ already has the familiar order-four shear product, so the bound is sharp at all nontrivial dyadic depths within the distinct-exponent class.

## 3. Consequence for compiler design

The previous three-leg solvable increment H_r=C_(2^r)²×C_(2^(r−1)) relied on a repeated long exponent. The repeated pair gives a zero-cost non-diagonal upward direction, invalidating the valuation bound that holds on distinct legs. That is precisely the structural feature also allowing a centerless subgroup to enter the ordinary tower. Thus it cannot be replaced by a distinct-exponent register if the requested first-step observable is exponent increment.

To pursue a genuine abelian-to-abelian return increment, Gauss's remaining distinct-exponent entrance would have to gain its order in a later nonabelian stage, not at the first Aut. Or one must permit a persistent nonabelian carrier that still reads a repeat-enabled increment. This is a narrower rigorous constraint than an appeal to abstract growth. We do not claim subsequent nonabelian steps stay exponent-bounded, nor that no abelian-return increment exists.

The path proof is the old marked table overlap as a weighted directed walk: into a higher exponent costs a uniformizer step, into a lower exponent loses height, and a diagonal move spends one bit. The repeated leg is exactly the zero-cost route missing from this version of the Recamán/tournament counter. It directly joins the 3-leg dyadic clock, p²qr-type exponent distinctions and the integral height comparison theme.
