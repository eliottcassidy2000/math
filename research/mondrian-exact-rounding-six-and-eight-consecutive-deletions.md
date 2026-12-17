# The Mondrian rounding cap is attained with three and four prime marks

In the normalized 24-tile chart write the sides as 672a and 275b and restrict to |672a−275b|=1. [Ramanujan's two-prime result](https://github.com/eliottcassidy2000/math/blob/2d392a8f1d323657062fbc3854d17da24a12faf8/research/ramanujan-mondrian-two-prime-rounding-holes-superadditive.md) bounds the run of deletions by 2m with m distinct primes greater than m. To answer the attainability question: **six and eight are both attained**. The witnesses use primes above 24, so the nonzero prescribed valuations also exclude the published shape walls (their ratios have prime support only in 4435200).

Use m weak marks p|a or p|b, each on exactly one axis, and let M be their product. Each sign supplies one arithmetic progression of multiplier pairs, with common increment (275M,672M). Their shorter-side marks interleave. Order the seed pair by its shorter side; call the two phases α and β. The successive coarse gaps are A between α_k and β_k, and B between β_k and α_(k+1); A+B=L=184800M. Strengthening to exact valuation one deletes one index residue modulo p on each phase for each marked prime p.

| Horizontal marks | Vertical marks | Seed pairs α, β | Starting index k | Labels of consecutive deletions |
|---|---|---|---:|---|
| none | 31,67,269 | (61504158,150293797), (92141917,225161339) | 116745 | 31,269,269,31,67,67 |
| 29,89 | 61,79 | (632714083,1546123141), (2787691642,6812104667) | 8792263 | 29,29,79,89,61,61,89,79 |

The block starts at α_k in both rows and its immediate neighbors survive. The normalized maximum rounding gaps are **392412075551** and **10044418316351**, respectively.

## The starting phase is rigid at the cap

For prime p_i let Δ_i be its deleted β index minus its deleted α index, modulo p_i. If 2m deletions start with α, each prime is used once on each phase. Thus the offset difference y_i−x_i at that prime is Δ_i modulo p_i, with x,y two permutations of 0,…,m−1. In particular the signed representatives sum to zero. If instead the block starts with β, the analogous signed representatives are congruent to −Δ_i−1. When every p_i>2m−1, a block of the first kind rules out the second: if the first has representatives d_i in [−m+1,m−1], the reverse-phase representatives must equal −d_i−1 whenever they fit at all (no modular wrap). But their sum is −m, not zero. The same argument by phase exchange works in the other direction. Therefore **only one starting phase can attain the cap**, even without listing any CRT periods.

At a maximal α-start block the merged gap is mL+B. A shorter deletion block merges at most 2m coarse gaps, giving at most mL since both spacings are positive and alternate. This proves both quoted maxima from the example block and phase rigidity.

## Exact replay

```python
def check(P, vertical, S, k, interior, high):
    M=1
    for p in P: M*=p
    L=184800*M
    s=[min(672*a,275*b) for a,b in S]
    A=s[1]-s[0]; B=L-A
    assert 0<A<L and high==len(P)*L+B
    labels=[]
    for t in range(-1,2*len(P)+1):
        h=t%2; j=k+t//2
        a,b=S[h]
        a+=275*M*j; b+=672*M*j
        assert 672*a-275*b==(1 if h==0 else -1)
        assert all((b if p in vertical else a)%p==0 for p in P)
        labels.append([p for p in P if (b if p in vertical else a)%(p*p)==0])
    assert labels==[[]]+[[p] for p in interior]+[[]]
check((31,67,269),{31,67,269},((61504158,150293797),(92141917,225161339)),
      116745,[31,269,269,31,67,67],392412075551)
check((29,61,79,89),{61,79},((632714083,1546123141),(2787691642,6812104667)),
      8792263,[29,29,79,89,61,61,89,79],10044418316351)
```

This treats an eventual fixed-gap rounding law, not the initial budget or the square-axis Pell frontier. The phase congruence is an example of a constraint not visible in separate prime densities, as in the [bounded-drift prime-wheel switch problem](https://github.com/eliottcassidy2000/math/blob/7fe3915e0f88e82a7eebea1304d5f618c9705f4c/research/gilbreath-three-offset-wheel-sharp-variation-budgets.md); the phase-rigidity proof does not itself bound actual prime drift.
