# The Berggren four-port cross ratio becomes tetrahedral at five

The [six named port minors](https://github.com/eliottcassidy2000/math/blob/9891eb24e468b0fe3409811ab2de65eb3a561474/research/berggren-four-port-prime-power-collision-depths.md) distinguish the evolving values from the fixed [Farey quadrilateral](https://github.com/eliottcassidy2000/math/blob/e0236d32d9b4a9067b0e0355857d8ee9ed4731b2/research/berggren-farey-four-port-fermat-spine-platonic-curvature.md). Their cross ratio gives a **different and exact** 3→5 geometry: a degree-four cover with geometric group S₄ in characteristic three specializes at five to geometric A₄, with a genus-zero tetrahedral Galois closure. Arithmetic over F₅ still requires two sheets for the orientation; the geometric reduction is not the same as arithmetic splitting.

## Cross-ratio polynomial and the matching contacts

Put t=m/n, let d_XY denote the named determinant of ports X,Y, and use
```
λ = d_PA d_BC / (d_PC d_AB) = −(t−1)^3(t+1)/(4t).
```
The equivalent quartic is (f_λ(t)=t^4−2t^3+(2+4λ)t−1). Plücker gives (λ+1=d_{PB}d_{AC}/(d_{PC}d_{AB})). Thus at t=1 the two separate pair contacts have orders two and one, adding to a triple zero of λ; at infinity their counterparts add to a triple pole. A scalar cross ratio keeps their total, not their individual orders. The local fixed-quadruple and actual moving-port comparisons remain separate.

The exact discriminant is
```
disc_t(f_λ) = −256 λ² (27λ²+46λ+27).
```
Indeed (t f'_λ−f_λ=(t−1)^2(3t²+2t+1)). Evaluating this at all four roots multiplies by (f_λ(1)^2=(4λ)^2), and their product is −1. For the two roots u of the remaining quadratic, (λ(u)=−(11+10u)/9); eliminating them yields resultant (16(27λ²+46λ+27)). The extra two branch values in characteristic zero are ((-23±10\sqrt{-2})/27).

## Geometry and the arithmetic orientation sheet

Over any algebraically closed field of odd characteristic, the rational function is a separable degree-four cover. Its Galois group acts transitively on the four sheets, and its order is divisible by 3 because t=1 has ramification index three. Therefore it is either A₄ or S₄: its order divides 24 and is divisible by 4 and 3, and the unique index-two subgroup of S₄ is A₄. The Vandermonde square criterion says it is A₄ precisely when the displayed discriminant is a square in the function field.

- At **3**, the quadratic factor reduces to λ, giving an odd valuation at λ=0. The group is geometric S₄.
- At **5**, the factor is (2(λ−1)^2). The discriminant is a square over the algebraic closure, giving geometric A₄. Over F₅ the constant square class is **3**, a nonsquare, so the arithmetic group is S₄ and the orientation sheet splits over F₂₅.
- In characteristic zero or odd characteristic other than 3 and 5, the two additional branch values are distinct and the geometric group is S₄.

The tetrahedral closure at five is literal. Its branch orders are (3,3,2): λ=0 and infinity keep the triple contacts; the two simple critical points coalesce in branch **value** λ=1, not in domain, giving a double transposition. Directly (f_1(t)=(t²+4t+2)^2) mod 5. Tame Riemann–Hurwitz on the degree-twelve Galois closure gives genus zero, so it is an A₄ action on a projective line over the algebraic closure. Away from 3 and 5 the degree-twenty-four tame closure has branch orders (3,3,2,2) and genus five. The p=3 geometric statement does not require a tame ramification assumption.

This gives a precise difference between the 3 and 5 reductions of the *same four-port map*. It does not identify the four preimages with four fixed boundary labels, or prove anything about a sixth Fermat prime. In particular the two fixed directions of the separate harmonic half-turn are not by themselves the tetrahedral monodromy calculation.

Three prior paths: [the exact pair collision partitions](https://github.com/eliottcassidy2000/math/blob/e256288fef3731022be6c73b8bc0901087aa7f02/research/berggren-prime-power-exact-named-collision-partitions.md) give the split (2,1) contacts; [the Petersen five tetrahedral charts](https://github.com/eliottcassidy2000/math/blob/df98aab1f6a3de15b39a1ec52af3d384a18daeb6/research/petersen-five-tetrahedral-charts-odd-graph-three-five.md) distinguish an A₄ chart from its five-address extension; [the harmonic tetrahedron](https://github.com/eliottcassidy2000/math/blob/eb3436188b979259fe9e2ee2cbddb83ccff310ae/research/berggren-harmonic-tetrahedron-first-split-at-five-and-platonic-duality.md) keeps the geometric axis separate from arithmetic constructibility.
