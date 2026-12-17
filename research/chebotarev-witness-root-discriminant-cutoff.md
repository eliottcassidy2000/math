# The Chebotarev witness cutoff with a root-discriminant constraint

The [directed M50899 transfer](https://github.com/eliottcassidy2000/math/blob/3eeb6c7842173e6496a4fd9b47e436eacf365585/research/heraclitus-chebotarev-directed-cyclic-transfer.md) preserves the abelian constant 3/2 on the upper side and gives an explicit variable lower surcharge. The [M45190 witness comparison](https://github.com/eliottcassidy2000/math/blob/e2818d2ddd31cce9f0fecc1ee9d8f9e85826710a/research/heraclitus-chebotarev-source-lesser-degree-prime-cutoff.md) had let the degree and discriminant vary independently. They cannot: the discriminant floor is large exactly where the degree term threatens to dominate. This is the [atlas A02 one-height rule](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) applied to the same field on both sides of an inequality.

## Cutoff

Keep the same abelian input w363873(3/2) and the same degree-one witness avoiding r. Put n=[L:Q], d=log|disc L|, a=log r, T=n+d+a+2, w=log T and b=r₁(L)/n. For sufficiently large T, one can take a norm cutoff u² with
```
κ = 1 + log(4π) + γ + b,
u = (6/κ) T [w² + 4w log w + M w],
```
for a uniform constant M. Thus any leading constant λ>6/(1+log(4π)+γ)≈1.46048 in u=λT(log T)² suffices uniformly, rather than >6 from the independent-variable comparison with vanishing transfer loss. On totally real fields the leading bound is about 1.17457. Alternatively, using only the Minkowski inequality, replace κ by 3−log(4/π)+b log(4/π). These are replacements for the asymptotic cutoff under the source's existing analytic hypothesis, not unconditional prime-witness bounds, a Lean replay, or a reconstruction of the global shtuka.

## Proof

Let I=∫₂^(u²) dt/log t and ℓ=log u. M50899's directed estimate, with its exact majorant rather than the coarser universal 1/37, gives
```
δ [I − (3/2)u(d+2nℓ) − (nπ(u)/2+d/log 2)] ≤ c .
```
In the absence of the witness, the disjoint residue-degree count gives m c≤n(a/log 2+π(u)/2), with m=[L:K] and δm≥1. Therefore a sufficient scalar inequality is
```
u²−2 > 2ℓ [(3/2)u(d+2nℓ) + nπ(u)+(d+na)/log 2].
```
We used only I≥(u²−2)/(2ℓ). For u comparable to Tw², π(u)≤u and n,d,a≤T make the right hand side divided by u² equal to 6nℓ²/u+O(1/w), with an absolute uniform implied bound on the remainder. The extra directed loss is not a new leading constant.

The unconditional root-discriminant inequality in [Odlyzko, equation (2.5)](https://www-users.cse.umn.edu/~odlyzko/doc/arch/discriminant.survey.pdf#page=16) gives d≥n(log(4π)+γ+b)−O(n^(1/3)), enlarging the constant to cover small n. Hence n/T≤1/κ+O(T^(-2/3)). For the alternative, [Minkowski and the factorial estimate](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/NumberField/Discriminant/Basic.html) give d≥n[2−(1−b)log(4/π)]−O(log(2n)) instead. In either case we can bound n/T by 1/κ+o(1/w), uniformly in signature.

For the asserted choice of u, ℓ=w+2 log w+log(6/κ)+O_M(log w/w). Consequently the leading ratio is at most
```
1 + [2 log(6/κ) − M]/w + o(1/w).
```
Choosing M to absorb the uniform O(1/w) remainder establishes the strict inequality for sufficiently large T. The term 4w log w is the cost of replacing log u by log T in the leading quadratic, not a further density loss. No assertion is made that a number-field family attains the asymptotic discriminant floor or that this is optimal among alternative prime-witness methods.