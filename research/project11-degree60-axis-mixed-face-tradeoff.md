# Repairing one mixed Witt face costs all forty fixed-multiplier faces

In the [Hadamard degree-60 quartet](https://github.com/eliottcassidy2000/absolute-shtuka/blob/80cebbd490f732cb9bcacb404a2a49802a96d4be/notes/project11-degree60-four-faces-no-common-witt-line.md), fix a residue z-slice as in the [ratio and face-orbit count](https://github.com/eliottcassidy2000/math/blob/6e3dbe5db187f6a83b64a2610af28fec5a9970ea/research/project11-degree60-shared-ratio-normal-gauge-and-face-orbits.md). In grid coordinates (u,t)∈F₅*×F₅, there are 40 fixed-u triples, 20 fixed-t triples, and 80 non-axis triples that are already collinear in residue. (Here u denotes the first grid coordinate, *not* the first-arm correction below.)

**Exact tradeoff modulo 25.** For arbitrary ambient lifts of the two moving coordinates:
- If any non-axis triple lifts as a line, no fixed-u triple can be collinear. There are then at most 40 total collinear triples in the slice: 20 non-axis and 20 fixed-t. This bound is attained, with one shared-axis face repair, at every precision.
- If no non-axis triple lifts, at most the 60 axis triples can lift; the original private lifts attain all 60 simultaneously at every precision. Thus the largest **total** number of collinear triples in a slice is 60, but keeping one mixed face costs all 40 fixed-u faces.

## The obstructing coefficient is common to all four mixed face types

Use Hadamard's projected corrections U,V∈K=F_(5^5), after dividing the first arm by x and tracing to K, and put δ(y)=σ(y)−y=1 as an operator convention δ=σ−1. The two linear conditions for faces 012 and 013, relative to the shared chord 01, are
```
A: δ(2+3δ)U − δ² V       = 4y+2y²+4y³,
B: δ(1+2δ+4δ²)U − δ²(3+δ)V = 2+3y+3y²+2y³.
```
The corresponding conditions for faces 023 and 123 are B−(3/2)A and B−2A. To see this before row elimination, let h_j be the projected first-minus-second first-digit error relative to phase zero, with h_0=0. In the residue coordinates the differences from phase 0 are j in both arms, so A and B are h₂−2h₁=0 and h₃−3h₁=0; the two other face conditions are h₃−(3/2)h₂=0 and h₃−2h₂+h₁=0. This uses only the mod-five secant ratios, not a common lifted ratio.

In all four equations the donor term has degree at most two, since it is divisible by δ². The coefficient of δ on the first arm is 2,1,3,2 in face order A,B,B−(3/2)A,B−2A, while the coefficient of y³ on the right is 4,2,1,4. The leading coefficient of δ(y⁴) is 4. Thus every mixed face forces exactly
```
[y⁴] U = 3 in F₅.
```
By Frobenius translation of the **same** lifted pair, any non-axis triple anywhere in the slice imposes one of these same four face tests on the marked corrections. The normalized relative trace was allowed to discard other channels only in a necessary equation; therefore this conclusion holds also for unrestricted ambient corrections.

## Why every fixed-u line disappears

For a fixed multiplier u, the X coordinate and the Z coordinate are already exactly fixed in the standard lifts, not just modulo five: the corresponding phase differences are divisible by 4 and 3. Thus along three such phase marks at distinct t=a,b,c the projected first-coordinate difference is the common unit multiplier times 5 times differences of U(y+t). The second-coordinate differences have unit residues b−a and c−a. A line modulo 25 therefore requires the projected polynomial
```
(b−a)(U(y+c)−U(y+a)) − (c−a)(U(y+b)−U(y+a))
```
to vanish. Its y² coefficient is 6[y⁴]U (b−a)(c−a)(c−b), nonzero for the required [y⁴]U=3. (Terms of degree three or less cannot affect that coefficient.) Hence none of the 40 fixed-multiplier axis triples survives. This compares the axes with the same correction, not with separately optimized lifts.

The orbit count already bounds the non-axis part by 20 and gives an all-order lift attaining it. In that shared-axis construction the whole second moving coordinate still lies in S+Z, so phase differences divisible by 5 and 3 fix it exactly. All 20 fixed-t triples therefore survive along with the 20 mixed ones. The private pair X+Z,Y+Z fixes the corresponding coordinate on each axis independently, giving the alternate 60-axis certificate. This is complementary to [Shannon's norm-one residual and exact second Smith factor](https://github.com/eliottcassidy2000/math/blob/42801a59d78f2c0887bf2db32ad2012841cf5980/research/project11-degree60-fourth-face-residual-norm-one-quadratic.md): the named y⁴ digit controls which whole class of other faces must be forfeited, while the residual identifies the failure within a mixed quartet.

Fixed local chart, not a cross-prime lifting rule.
