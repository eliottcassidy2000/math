# Two fixed coefficient reads recover the actual fourth-face defect at every digit

Work in the [marked shared-donor chart](https://github.com/eliottcassidy2000/absolute-shtuka/blob/501f2e27fc900f18feb3be54ecd210b6177cc7c7/notes/project11-actual-fourth-residual-second-digit.md), not the [supplied shifted quadratic model](https://github.com/eliottcassidy2000/math/blob/2e9ecc354b1179392b0dfacdeb5559ae226ce71a/research/project11_shift_residual_witt_traces_exact_anchoring_and_singular_pair.md). Keep the fixed Y basis and write E_i for the Y^i coefficient of the actual divided defect. Then for two pairs of donor parameters
```
min_i v_5(E_i(a,b)-E_i(a',b'))
  = min(v_5(E_1-E'_1), v_5(E_3-E'_3))
  = min(v_5(b-b'), 1+v_5(a-a')).
```
Thus at precision 5^n, the reported linear and cubic coefficients recover b mod 5^n and a mod 5^(n−1), and with them the entire defect. The exact number of defects is 5^(2n−1). One scalar mod 5^n cannot suffice for n≥2. Dividing the cubic read by 5 balances the interface: (E_1,E_3/5) is a bijective isometry of Z_5² in the ordinary max norm.

## Proof

Use the same row elimination as the [mod-25 replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3fbfce773c3233f48a6f62531d9164a7d375e071/replay/degree60-actual-fourth-residual-second-digit.cjs). Before imposing the last row, let g be the remaining right-hand side after solving for the four nonconstant coefficients of v; set E=L_3(v)/5. All the pivots and the chord denominator reduce to constants independent of a,b,t, and are units. In the restricted power-series algebra the dependence before division is through 5a,5b,5t; therefore modulo 5^j the undivided expressions have total parameter degree at most j−1. This follows by geometric expansion about the constant unit of each inverse and is preserved by elimination.

The following small coefficient checks can consequently be made by interpolation at a,b,t=0,…,4:
```
g ≡ 0 mod 25;  (g/25) mod 5 = 2b²−t
E mod 5 = (3t+2b) + (2b+2)Y + Y²  (before solving g=0).
```
For the first check use a degree-one polynomial mod 25 and then degree two mod 5; for the second the undivided coefficients vanish mod 5 and the divided reductions have degree at most one. The equalities are polynomial identities at the indicated precision, not only identities as functions on field points.

Solving g/25=0 gives a restricted integral analytic t=t(a,b) by contraction: write g/25=2b²−t+5G and iterate t=2b²+5G. Modulo 25, t=t_0+5G(a,b,t_0), t_0=2b², where G mod 5 has total degree at most three by the same degree bound. In particular after fixing b mod 5 its degree in a is at most three. The reduction of E_3 is identically zero before solving g, so E_3/5 is integral analytic. To see its reduction as a polynomial in a for fixed b, only t=t_0 mod 5 is needed: the pre-solution reduction of E_3/5 has degree at most two because L_3 was divided by 25. The mod-25 replay shows the slope of E_3/5 in a is 1, by comparing all five a residues for every fixed b. Since the degree in a is at most two, this is a polynomial identity in a at each fixed residue b. The reduced balanced map has form (2b+2,a+J(b)) on the five named b residues, and its Jacobian, in the variable order (b,a), is triangular with diagonal 2,1. It is bijective modulo 5; Taylor expansion modulo successive powers of 5 now gives a unique lift at every depth.

For the unbalanced metric, every coefficient has reduction independent of a after solving t, as a polynomial (substitute t_0 into the displayed identity). Thus varying a by 5^h changes each raw coefficient by a multiple of 5^(h+1). If v_5(b−b')≤v_5(a−a'), the linear coefficient attains the lower bound, by its unit b-derivative (affine reduction handles valuation zero). Otherwise the divided cubic coefficient attains v_5(a−a') by its unit a-derivative (again affine in a at each fixed residue b), and the raw cubic attains one more. This proves the valuation formula.

## What survives a coherent tower

The two raw coefficient forms are fixed base-linear reads, equivalently trace against the fixed dual basis. After the base change of the coefficient algebra, apply a [coherent trace-one retraction](https://github.com/eliottcassidy2000/math/blob/92cfe335fbca912ce7d0b018d2893e94868fdbbf/research/project11-witt-tower-weighted-trace-one-coherent-mark.md) after forming the defect, coefficient by coefficient. Already named base values and their distinctions are retained at every layer without a new independently chosen mark for each comparison; the one compatible family is still part of the frame. For tower parameters x=(a,b) within 5^h of a base point, h≥1, projection before and after the balanced read agree mod 5^(2h): expand around that base point, use linearity on the constant and first-order terms, and note that the integral remainder is divisible by 5^(2h). This assertion is only about the specified analytic formulas after scalar base change. It does not identify the lifted quartet's actual normalized residual with this chart, prove a multiplicative retraction, or identify the Lean-selected pivot.

Related dictionary: [synchronized marked lifts](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/synchronized-marked-lifts) keeps names fixed, while the [hidden-lift comparison](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/frobenius-core-projected-packet-to-affine-lift-compatibility.md) distinguishes a projected packet from a genuine shared lift.
