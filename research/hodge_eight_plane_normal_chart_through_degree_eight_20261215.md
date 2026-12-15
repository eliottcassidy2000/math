# The eight-plane X0 normal chart has no denominator through degree eight

For the [fixed eight-plane sextic and source](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), the [open normal-chart statement](https://prove2.me/theorems/2e4bc1ba-4e16-58c0-8dc5-438b5c7171c8) asks for a pole-one certificate with denominator F_0 S, where F_0=∂F/∂X0 and A=X0³Y0³. No such certificate has deg S≤3, even with arbitrary complex numerators of the required parity. In fact this also excludes D=F_0 S+FT at the same degree. It is an obstruction for the stated normal chart, **not** an unrestricted degree-eight bound. Compare the [existing unrestricted degree-six and Hessian work](https://github.com/hodge-computer/sextics/discussions/176) and the independent [degree-seven polar tests on all six coordinate charts](https://github.com/eliottcassidy2000/math/blob/15b4971e062d2e36dc6b3bc0f0dace4f2dcf580e/research/heraclitus_hodge_eight_plane_degree_seven_coordinate_polar_obstruction_20261215.md).

## Necessary square condition over characteristic zero

Let J=(F_0,…,F_5). The [normalized equations](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/docs/01-certificates.md#one-denominator-and-the-normalized-equations) are N(F)=A D and D div N−N(D)∈(F). Write D=w(F), using w=S e_0+(T/6)ε, where ε is the Euler field. As the six partials are a regular sequence, N−Aw is a Koszul syzygy of the partials, hence all its components lie in J. Modulo J, F=D=0 by Euler’s identity, so the second equation implies A·w(D)=0. Moreover w(D)≡wᵀ Hess(F)w modulo J. The Euler cross terms vanish there because Hess(F)·ε=5∇F. Thus every certificate of this shape requires

```
A F_00 S² ∈ J,    F_00=∂²F/∂X0².
```

Here D and S are even in the Y variables. These are tests of the same marked normal direction, rather than a replacement by an abstract rank or a sufficient construction.

## Two exact finite rank tests

Modulo 101, append columns A F_00 m to the odd degree-(10+2s) Jacobian matrix for each even monomial m of degree 2s, where s=deg S. The ranks are:

| s | odd output dimension | Jacobian rank | augmented rank | domain dimension |
|--:|--:|--:|--:|--:|
| 1 | 3080 | 2214 | 2226 | 12 |
| 2 | 5796 | 5052 | 5118 | 66 |
| 3 | 10152 | 9684 | 9902 | 236 |

The Jacobian ranks equal the characteristic-zero Koszul dimensions. For replay of the dimension formula, take the six derivative signs as three even and three odd: in the degree-L odd quotient, subtract/add the degree-(L−5j) component of parity one minus the sum of signs for each size-j subset of the six generators. The regular-sequence hypothesis over characteristic zero also follows from the [exact smooth Fermat reduction mod 5](https://github.com/hodge-computer/sextics/blob/main/data/eight-plane-configuration/checks.json). Hence reduction at 101 does not add any false Jacobian obstruction: the denominator-reduced integer Jacobian matrix has a unit minor at its correct rational rank. This gives unchanged rank and a saturated image over the localization at 101.

For s=1,2 the table makes multiplication by A F_00 injective into the Jacobian quotient on the indicated entire even monomial space. Degree zero is also excluded, by multiplying the condition for a nonzero constant S by X0² and using the s=1 test. For s=3 the kernel has dimension at most 18 over characteristic zero. It contains J_6^even, of dimension 18, so one obtains the **exact** necessary condition S²∈J_6^even.

For this last condition let s_i be the coefficients of S in the 28 even cubics. Reducing S² modulo J_6^even over F_101 gives 218 homogeneous quadrics in the s_i. Their variable multiples span a dimension-3676 subspace of the 4060-dimensional cubic space. In this span lie the pure cubes of 27 of the 28 variables. Any geometric solution therefore has support only on the remaining variable, the coefficient of X0 X1 X2. Its square survives in at least one of the 218 quadrics. So the equations have **no projective solution even over the algebraic closure of F_101**. This last check is necessary: the cubic span does not have full rank.

It rules out a complex S: existence for this rational polynomial system over C would imply existence over the algebraic closure of Q; scale the coefficients to have a nonzero reduction at a place over 101. The equal-rank Jacobian block in degree six (rank 18 mod 101 and in characteristic zero) gives saturation there too, so the reduced S would give a projective solution just ruled out.

## Reproduce

Use [the exact C++ replay](https://github.com/eliottcassidy2000/math/blob/3e5e9988e4de75d0c53e77ff8b7be78612ff3277/research/hodge_eight_plane_normal_chart_rank_replay_20261215.cpp), compiled with a C++17 compiler and optimization. Supply as stdin the 236 lines of six exponents followed by the coefficient mod 101. The following parser reads the pinned instance locally:

```python
import re
from fractions import Fraction
text = open("instance.rec").read().split("F: ", 1)[1].split("\nA:", 1)[0]
for term in re.split(r"\s+\+\s+", text.strip()):
    match = re.fullmatch(r"(\d+)\*(.*?)(?:/(\d+))?", term.strip())
    num, body, den = match.groups()
    powers = []
    for name in ("X0", "X1", "X2", "Y0", "Y1", "Y2"):
        m = re.search(name + r"(?:\*\*(\d+))?", body)
        powers.append(int((m.group(1) or "1")) if m else 0)
    q = Fraction(int(num), int(den or "1"))
    print(*powers, q.numerator * pow(q.denominator, -1, 101) % 101)
```

Run the executable with arguments `1 2 3` for the rank table, and separately `square` for the final no-projective-root check. No Lean build, upstream submission, or existence claim is made. The specified normal chart can next be investigated at deg S≥4, or the denominator can leave the chart entirely.
