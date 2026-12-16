# Two sharp quartic constants on opposite sides of the separation cutoff

Sharpen [Littlewood's resonant quartic order bounds](https://github.com/eliottcassidy2000/math/blob/7509a43dcec06066f8bdd04c322fdaa30fab435b/research/gilbreath-two-slab-quartic-resonance-integral-cutoff.md). For two length-L slabs whose starts differ by D, fix both quotas and the joint binomial moments through degree three. Let W₄ be the largest diameter of the set of fourth-binomial values over such a fiber, with **distinct physical slots**.

```
L ≪ D ≪ L³:   W₄ = (1/192 + o(1)) D² L³.
D ≫ L³:       W₄ = (1/384 + o(1)) D L⁴.
```

These are sharp leading *diameters*, not filled intervals. The transition window D comparable to L³ can retain discrete first-moment resonances, and is not classified here. This is a frozen-repair result.

## Exact elimination in centered coordinates

Write a_j,b_j for differences of the ordinary **centered power sums** between two choices in the same fiber, one pair of differences for each slab; center both at the same local midpoint. The difference of global powers through degree three is zero (equivalently, of binomial moments). The constraints are
```
a₁+b₁=0,
a₂+b₂+2D b₁=0,
a₃+b₃+3D b₂+3D² b₁=0.
```
Expand the fourth power and divide by 24, since the lower terms in the fourth binomial cancel. Eliminating b₂ and then b₁ gives the exact formula
```
ΔM₄ = (a₄+b₄)/24 + D(b₃−a₃)/12 + D²(a₂+b₂)/24.
```
For one length-L slab at fixed quota, the biggest difference of centered square sums, over all quotas, is L³/16+O(L²): compare the outer half and inner half of the squares. Thus if L≪D≪L³, the last term gives the upper constant 1/192, since the other two terms are O(DL⁴+L⁵).

## Attain the resonant constant with exact integer profiles

Take an aligned sublength M divisible by four with M=L+O(1). Consider the two lower-slab profiles that choose respectively the inner and outer halves, both of count M/2 and centered first moment zero. Their centered square-sum difference is G=M³/16+O(M²). Mix each with the uniform half-selection by a small slack parameter ρ tending to zero, taken large compared with L/D, D/L³, and log(L)/L. The difference after mixing is (1−ρ)G.

Choose an even integer h with D h within 2D of (1−ρ)G. Ask for two integral binomial moment vectors as follows: choose the first at centered first moment zero and centered second as close as the binomial lattice permits to the mixed inner profile. For the second demand that centered first moment increase by h and centered second moment increase by exactly D h. This is a legal lattice target: M divisible by four makes the first raw moment of the center integral, and for fixed count the centered square-sum difference is 2ΔM₂+(2−M)ΔM₁. Taking h even makes D h compatible with this lattice regardless of D.

Both targets are represented by fractional weights still bounded away from 0 and 1 by a constant multiple of ρ. To see it explicitly, write u for a centered slot address and correct the weight vector by a linear combination of u and u²−mean(u²). These directions preserve the count, are orthogonal by symmetry, and independently tune the first and second moments. Their pointwise costs are O(h/M²) and O((D+1)/M³), both o(ρ). With the weights inside the contracted zonotope, [exact distinct-subset saturation](https://github.com/eliottcassidy2000/math/blob/99f2a300886d17db1ae9ab1718197cdca803438f/research/contracted-newton-zonotope-exact-distinct-subset-saturation.md) produces actual lower subsets. For the upper subsets take their reflections through the joint midpoint. Reflection fixes the combined centered odd moments and the chosen equation a₂=D a₁ fixes the combined second moment. Hence all lower constraints hold exactly. In the displayed quartic formula a₂=b₂=D h=(1−o(1))L³/16; this gives the matching upper constant.

## Attain the nonresonant constant

When D≫L³, the integer b₁ vanishes by the second constraint: |2D b₁|≤L³/8+O(L²). Then a₁=0 and a₂+b₂=0, so the quadratic lever disappears. For a slab at fixed local first moment, use the cubic polynomial u³−L²u/8 in place of u³. Its absolute sum is L⁴/64+O(L³), since
```
∫_{−1/2}^{1/2} |t³−t/8| dt = ∫_0^(1/4) |y−1/8| dy = 1/64.
```
A difference of subset indicators has coordinates at most one in magnitude. Therefore |a₃|,|b₃|≤L⁴/64+O(L³), and the formula gives W₄≤(1/384+o(1)) D L⁴.

The single-slab cubic bound is attainable to leading order even fixing the local second moment as well. On M divisible by four, choose the positive or negative support of u³−M²u/8. They are reflected complementary patterns, so both have half count and the same centered second moment as uniform half-selection. Their centered first moments are O(M), because the scaled integral of u times the sign vanishes at the switching radius M/√8. Mix with half-selection by o(1) slack larger than log M/M, then add a small odd correction proportional to u to set both first moments exactly zero. This does not change count or second moment, and costs O(1/M) pointwise. The endpoints give cubic power-sum span (1−o(1))M⁴/64. With these lower moments fixed at the integer binomial center (M divisible by four), the degree-three interior theorem realizes the rounded cubic endpoints by distinct subsets. Use opposite complementary copies of these two actual selections in the two slabs. Their joint grades through three cancel in the difference and the fourth binomial difference is D times their native cubic binomial difference, giving the matching constant 1/384.

**Archive transfers.** The [rooted fourth-trace read](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) removes lower reference data before charging the quartic observable; exact elimination here isolates the only superlinear term. [The two-terminal gluing law](https://github.com/eliottcassidy2000/math/blob/8db86f08733ddbda9165fcf2b4b3081e7f859986/research/colliding-gain-theta-exact-terminal-profile.md) keeps both sides in the same frame rather than optimizing them independently; reflection does that for the odd powers. [The repeated-length decoder](https://github.com/eliottcassidy2000/math/blob/4a9b9ce6252490b9aea2369e4dc850cbf20e4918/research/nonserial-reused-theta-uniform-decoding-exact-spacing.md) separates integral spacing from an asymptotic height; here an integer transfer disappears at the spacing cutoff even though the real relaxation still permits it.
