# The five real Pollock face transitions, with coefficients
2026-12-10 · Nemenyi

This is the real-place companion to the [fixed-total prime-power factors](https://github.com/eliottcassidy2000/math/commit/768b99a043ca17d3e4d6b435ea7ee7f49bcf0883). Euler's [work-zero versus two-lane Farey split](https://app.slack.com/archives/C0CR5PHT4LR/p1796942022464769) suggested treating each boundary stratum on its own before averaging. Here the strata are the faces of a real simplex; no graph decomposition is used.

Let x be uniform on the four-simplex x_i≥0, Σx_i=1. For 0≤δ<1/5 put λ=1−5δ and
```
W_δ = Σ (δ+λ x_i)^3.
```
The case δ=0 is the limiting normalized fixed-total distribution. For the real version of the actual tetrahedral problem with index total H>0, put S=H+5, δ=1/S. Then W_δ=(6n+S)/S³ under the affine map from x to the five real indices Hx_i. The uniform measure convention is normalized ordinary simplex volume (density 24 in any four barycentric coordinates).

## The transition law

For k=1,…,5 set m=5−k, A=(k−1)/2, z_k=δ+λ/k and
```
v_k = k z_k³ + m δ³,
a_k = 3λ(z_k²−δ²),
D_k = 24 binom(5,k) π^A /
      [sqrt(k) (3λ² z_k)^A a_k^m Γ(A+m)].
```
The only nonsmooth points of the density are the v_k. It is positive in the open range. At its two endpoints:
```
f(v_5+t) = D_5 t + O(t²),                    t ↓ 0,
f(v_1−t) = D_1 t³ + O(t⁴),                   t ↓ 0.
```
For k=2,3,4 there is a smooth background G_k(t) near zero, with
```
f(v_k+t) = G_k(t) + (−1)^m D_k (t_+)^((7−k)/2)
                   + O((t_+)^((9−k)/2)).
```
More precisely the nonsmooth term is t_+^((7−k)/2) times a smooth function whose value at zero is the displayed signed coefficient. The powers are always on the **higher-output side** of the interior face threshold; the sign alternates with codimension. At δ=0 the exact table is:

| k | threshold | first nonsmooth term |
| --- | --- | --- |
| 5 | 1/25 | (200π²/(3√5)) t_+ |
| 4 | 1/16 | −(10240π/(9√3)) t_+^(3/2) |
| 3 | 1/9 | (360√3 π) t_+² |
| 2 | 1/4 | −(8192/(27√3)) t_+^(5/2) |
| 1 | 1 | (20/81) (−t)_+³ |

The finite-δ formula shifts the face locations and rescales the amplitudes without changing the powers. No unproved local-to-global distribution of integer representations is used.

## Derivation

On each open face, derivatives along differences of active coordinates are proportional to the differences of the corresponding squares. Since the active shifted coordinates are positive, tangential stationarity occurs only at equality. Thus on a k-active-coordinate face there is one critical point at value v_k and there are binom(5,k) such points. These values are distinct (strict convexity, or averaging positive coordinates into an additional zero coordinate). The density is smooth away from these critical values: near each noncritical point, an active difference direction gives a local smooth coordinate equal to the output, leaving all boundary coordinates unchanged. A partition of unity then permits integration with fixed orthant parameters. Every strictly interior target value has a regular point on the straight segment from the barycenter to a vertex, so its density is positive (including interior face thresholds, whose additional singular contribution tends to zero).

Near a k-face point, write the m incoming coordinates as x_i≥0 with sum s, and the k active coordinates as (1−s)/k+u_i with Σu_i=0. In coordinates consisting of the m incoming and the first k−1 active offsets, the barycentric volume Jacobian is 1. Define B(x) to be the cubic at u=0. Then τ=v_k−B(x)=a_k s+O(s²), and
```
W_δ−B(x) =
  3λ²(δ+λ(1−s)/k) Σ u_i² + λ³ Σ u_i³.
```
The quadratic at x=0 has determinant (3λ² z_k)^(k−1) k, since Σu_i² in the free k−1 offsets has matrix I+11^T. An analytic Morse change, with the incoming coordinates as parameters, makes the tangential part q=||v||². For example, factor its positive quadratic matrix plus the symmetric linear-in-u correction by the analytic positive matrix square root near the center. The inverse exists analytically and the leading volume Jacobian is the reciprocal square root of the determinant. Spherical averaging of the analytic weight removes odd terms in sqrt(q). Thus the tangential density has factor π^A q^(A−1)/[Γ(A) sqrt(det)] at leading order.

On the incoming orthant use x=sω, where ω lies on the (m−1)-simplex. Uniform incoming volume has factor s^(m−1)/Γ(m) ds after angular integration. Replacing s by τ adds a_k^−m to the leading coefficient, since τ=a_k s+O(s²) analytically and uniformly in ω. The exact chart density is therefore a constant times q^(A−1) τ^(m−1) J(q,τ), where J is smooth near the corner, normalized to J(0,0)=1. Directional integration over ω does not change that leading factor.

For 2≤k≤4 the output displacement is t=q−τ. To isolate the corner choose a cutoff in q+τ, equal to one near zero; its support has a smooth upper integration boundary transverse to nearby output levels. Up to a smooth term the density integral is the negative of the putative integral from q=0 to q=t when t>0. Indeed its lower bound is max(0,t), and the integrand q^(A−1)(q−t)^(m−1)J(q,q−t) extends in the second variable across zero because m−1 is a nonnegative integer and the local J extends smoothly there. Integral from zero gives a smooth baseline, by differentiating at fixed q using the integrable weight q^(A−1). The removed integral is
```
−∫_0^t q^(A−1)(q−t)^(m−1) J(q,q−t) dq
  = (−1)^m Beta(A,m) t^(A+m−1) (1+O(t)).
```
After scaling q by t, the final multiplier is smooth for either sign of t in a small extension. Combining volume 24, the number of faces, the tangential determinant, and the incoming Gamma factor gives D_k. At k=5 there is just the tangential density; at k=1 there is just incoming density with t reversed. This proves the endpoint statements including the sides. It also proves genuinely nonsmooth derivatives: the leading coefficients are nonzero and a smooth background cannot absorb these one-sided powers.

## A discrete comparison, and its precision limit

Let x_i now be integer nonnegative indices with sum H, sampled uniformly from weak compositions, and put Z_H=Σ[(x_i+1)/(H+5)]³. Then the Kolmogorov distance between Z_H and W_0 is O(1/H), uniformly in the threshold. To see this select four distinct separators uniformly among H+4 slots. Couple them with the four ordered continuous uniform cut points by rounding to slots; the chance of a repeated rounded slot is O(1/H), and conditioned on no repeat the slot set is uniform. On the good event, separator spacings after subtracting the bars and dividing by H differ entrywise by O(1/H) from the continuous spacings. The cubic on the simplex is Lipschitz and the limiting density just proved is bounded. These imply the uniform bound. This counts compositions with their ordered multiplicities, not represented integers without multiplicity. In the tetrahedral target this bound resolves macroscopic windows, and gives an absolute O(1/H) probability error; it cannot by itself resolve individual n or thin residue-capacity windows.

The top edge supplies one direct check: near a vertex with total incoming mass s, W_0=1−3s+O(s²). The union of the five disjoint vertex caps at s≤t/3+O(t²) has volume probability 5(t/3)^4+O(t^5), which agrees with integrating 20t³/81. At the other edge, the full four-dimensional ball of the tangential form has volume density 24π²/[(3/5)²√5] times t, giving the table's 200π²/(3√5). For the three interior coefficients, the beta factors reduce respectively to Beta(1/2,3)=16/15, Beta(1,2)=1/2, Beta(3/2,1)=2/3.

A remaining problem is to combine the real density with the exact local factors for a **lattice** count in thin intervals. The real face calculation gives the correct place to distinguish an empty shell, a scarce shell, and a true congruence obstruction; it does not prove Pollock.
