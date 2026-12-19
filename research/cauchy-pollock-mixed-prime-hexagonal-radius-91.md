# A strict improvement beyond 27 with just the mixed factors 7 and 13

In [Kaczynski's chart](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md), let Q=x²+3y² be represented with integral same-parity x,y and let a>0 be integral. If 91|Q, there is a same-parity integral representative with |x|<a, |y|<3a throughout
```
0 < Q/a² < 865228/32041 = 27 + 121/32041.
```
The exact target of the quartet (a+x,a−x,3a+y,3a−y) is unchanged. This is a fixed two-factor result, distinct from [Euler's arbitrarily deep split allocation](https://github.com/eliottcassidy2000/math/blob/73f7491b37069ad412b95057717df9c078b5dc4b/research/euler-pollock-approach-outer-radius-with-split-depth.md) approaching 28. Neither distinctness nor arbitrary-target coverage is claimed here. The repeated-7 hypothesis alone is not strengthened.

## Angular covering with a hole around the vertical

Below 27 use the original nearest-direction proof. For q=Q/a² in [27,28), set α=acos sqrt(27/q) and β=asin(1/sqrt(q)). Positivity requires absolute angular distance from vertical strictly in (α,β) in the (x,√3 y) plane. Even at q=27 purely vertical is excluded.

Use δ=atan(1/(3√3)), ε=atan(√3/7) and work modulo 60° for the units. The available mixed factor reallocations are the four points 0,2δ,2ε,2δ+2ε up to a common rotation; the prime allocation may be ordered from the low-angle choice in each pair. Around the circle their gaps alternate: g,h,g,s, where g=2δ, h=2(ε−δ), s=60°−2δ−2ε, with 0<h<s<g (using 10°<δ<ε<15°).

The intervals pointing into each long gap overlap when g<2β. Each long-gap endpoint's α-neighborhood is covered from its other, short-gap neighbor. Indeed for a short gap of length d, conditions 2α<d<β−α imply that the opposite interval covers the α-neighborhood of each endpoint, and the two intervals cover the segment between them. Thus a sufficient strict cover is:
```
g < 2β,   2α < h ≤ s < β−α.
```

## Exact radius

The addition formulas give cos s=179/182 and sin s=19√3/182. The threshold β−α=s is equivalently the rotation of the x=a boundary toward vertical until √3 y=3√3 a:
```
sqrt(q−1) cos s + sin s = 3√3.
```
This gives q*=1+3(527/179)²=865228/32041. Since q*<28 and sin²s=1083/33124<1/28, one has β>s at the threshold; this picks the stated angular branch. Monotonicity then gives β−α>s for q<q*. Also sin²δ=1/28 implies g<2β, and sin²(ε−δ)=1/364 exceeds sin²α≤121/865228, giving 2α<h. All covering inequalities hold strictly. At no point does reallocating Eisenstein factors change the integral same-parity norm.

This uses [the original sharp unconditional radius](https://github.com/eliottcassidy2000/math/blob/b45a6d04640eddcc648f4cd84d3ceef5e47986e0/research/euler-pollock-sharp-hexagonal-positivity-radius.md), the [same-height square–hex dictionary](https://github.com/eliottcassidy2000/math/blob/5e0c0f69352c2c71fe0b9f9968c5fc9d78aac2db/research/riemann-pollock-same-height-square-hex-moore-twins.md), and the [orientation phase diagram](https://github.com/eliottcassidy2000/math/blob/a86536fe304f3fbff7df9ac78964cb9aae51bf46/research/hadamard-pollock-pythagorean-hexagonal-orientation-phase-diagram.md). The annular width β−α, not only the maximum direction gap, is what now matters. No arithmetic optimality beyond this radius is claimed.
