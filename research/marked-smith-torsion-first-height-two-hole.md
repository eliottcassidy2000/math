# The first genuinely coupled torsion layer

The [height-group model](https://github.com/eliottcassidy2000/math/blob/a353f0f5b109c459e137d943b07395423a768e8b/research/marked-smith-noncoprime-binary-areas-torsion-semigroups.md) describes primitive binary cyclic orders by finite-complement monoids in nonnegative heights with C_g coordinates. Primitivity leaves only the identity at height zero. The first possible hole at height two has an exact local equation and count.

Assume g≥2, and choose a splitting of the group by height, so the torsion coordinates add in C_g. Let B₁ be the torsion coordinates of any required height-one generators and B₂ those of required height-two generators. To omit (2,x), the allowable height-one set A must contain B₁ and avoid any pair (including repetitions) summing to x. This is precisely an independent transversal of the orbits of the involution a↦x−a: it can use at most one from each two-cycle and must avoid every fixed point.

Write f(x)=# {a:2a=x} in C_g. If x∈B₂ or if x∈B₁+B₁, the hole is impossible. Otherwise the smallest genus that omits (2,x) is exactly
```
g−1 + (g+f(x))/2 + 1 = (3g+f(x))/2.
```
At this minimum, there is one choice in each two-cycle, prescribed in the |B₁| two-cycles touched by B₁, and all higher sites are present. Consequently the number of such minimum-genus monoids is exactly
```
2^((g−f(x))/2 − |B₁|).
```
Indeed the lower bound counts the g−1 mandatory holes at height zero, the forced deletions in height one, and the hole x itself. At equality no further site can be absent. For the matching construction choose the indicated representatives, omit just x at height two, and include all elements of height at least three. The only closure condition left is the one under the involution. Required generators at any other height are then automatic.

In stable interior density the two marked generators have height at least three. The first genus with a height-two hole is then ceil(3g/2), and the exact number of primitive words at that genus **with such a hole** is
```
g odd:    g · 2^((g−1)/2);
g even:   (g/2) · 2^(g/2).
```
For odd g each x has one fixed point. For even g exactly half of x have none, and these win the genus budget by one. Each counted word has exactly one height-two hole, so the counts can be summed. Other words of the same genus may still have holes only at heights zero and one; these are not in the displayed count. The involution calculation is a new layer constraint beyond just counting degree-zero torsion. It is not a claim about the actual Project 11 quotient.
