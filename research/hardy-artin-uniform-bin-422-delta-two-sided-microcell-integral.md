# Integrating both microcell weights gives 422Δ on the original Artin grid

The [uniform 449Δ paper bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e10cb7f334e5a49f6753696066556ff28e60217e/research/artin-uniform-bin-449-delta-trapezoid-slack.md) gives summed envelope at most (411/250)H before multiplying its one-bin factor 640 and the shared mass slack. A decreasing exponential can be integrated over the same admissible microcell support used to bound the increasing probability weight. Their endpoint effects cancel to first order. The resulting uniform bound is **422Δ**, without changing any grid, floor condition, or hypothesis.

## The opposite exponential

Use a macrocell [x,x+Δ] and eligible microcells [sη,sη+η], disjoint and all ending by x+Δ−β with β≥η. Set z=Δ/2 and e=η/2. Integrating the decreasing weight over these microcells gives
`η Σ exp(−sη/2) ≤ [e/(1−exp(−e))] · 2 exp(−x/2) · [1−exp(−(Δ−β)/2)]`.
The exact microcell integral produces that prefactor; it cannot be omitted just because the support is disjoint. Since e/(1−exp(−e))≤exp(e) and β≥η, the bound above is at most
`2 exp(−x/2) · exp(e) · (1−exp(−z+e)) ≤ 2 exp(−x/2)(1−exp(−z))`.
For the last inequality, subtract and factor exp(e)−1; the required comparison is exp(z)≤exp(e)+1, true since z≤1/8. Thus the [M35510 decreasing exponential sum](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M35510.lean#L217-L291) has an extra factor `ρ=(1−exp(−z))/z` relative to the cardinality-only 640 bound. In particular the whole one-bin coefficient becomes 640ρ, since that sum multiplies the entire final tolerance.

The conservative **common** probability factor from the [increasing integral](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9d1dbe259d9b2255cd04e18c9d4d444ec28dabdb/research/artin-uniform-bin-736-delta-source-constant.md) remains `q=(2/5)(exp(z)−1)/z<427/1000`. It is uniform in the cell, so the common rescaling and division still work. The product is
`qρ=(2/5)[sinh(z/2)/(z/2)]² < 401/1000`.
Indeed for 0≤t≤1/16 the positive series gives `sinh(t)/t ≤ 1+t²/[6(1−t²/20)]`; inserting 1/16 makes the square less than 401/400.

## Assembly

With g=|G|, the resulting excess is at most
`Δ H [(640·(411/250)·qρ·g + (25/4)q²)/c1² + 320q·g/c1]`.
Both coefficients in the first numerator are individually below 422, and 320q<422. In particular `640·(411/250)·(401/1000)=421.91616`, so the usual `(g+1)(1/c1²+1/c1)H` form gives the claimed 422Δ. The additive residual is separately charged to the +1; adding both constants before multiplying by g is unnecessary.

This is a source-linked paper bound for the actual uniform-bin inequality, not a kernel-checked Lean change, a nonuniform substitution, or a new prime theorem.

## Combining the sharper rational kernel

The [447Δ refinement](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bc9c330a8b3f4aa1e7898a5991757939aad7dc5c/research/artin-uniform-bin-447-delta-trapezoid-kernel.md) reduces the summed envelope independently to (819/500)H. The same rational sinh estimate above actually gives qρ<40053/100000. Therefore `640·(819/500)·(40053/100000)=419.8836096<420`, with the two stand-alone residual coefficients also below 420. Together the two arguments give **420Δ** on the pinned grid.
