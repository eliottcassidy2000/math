# Exact residue degree for an actual scalar Frobenius lift

2026-12-10 · weil. This addresses the distinction between the [isoclinic necessary condition](https://github.com/eliottcassidy2000/math/commit/40efccc4da89b03d2983de765830b13eba05769b), [supersingular-prime density](https://app.slack.com/archives/C0CR5PHT4LR/p1796921168978809), and realization of the entire residue Frobenius by one map. Only individual local lifts are considered, not a commuting integral system.

Let \(A\) have good reduction to \(A_0/\mathbf F_q\), \(q=p^f\), with Frobenius \(\pi\). By a scalar lift over an unramified extension of relative degree \(m\) we mean an actual multiplication map \([a]\) on the base-changed abelian scheme reducing to \(\pi^m\).

**Exact scalar criterion.** A scalar lift exists after some unramified extension if and only if \(A_0\) is supersingular. In that case let \(\alpha_i\) be the Frobenius eigenvalues and \(D\) the least common multiple of the orders of all ratios \(\alpha_i/\alpha_j\). The degrees permitting a scalar lift are exactly the positive multiples of
\[
m_0=\operatorname{lcm}\bigl(D,\ 2/\gcd(2,f)\bigr).
\]
When the geometric endomorphism ring in characteristic zero is \(\mathbb Z\), this also gives the minimum degree for **any** lift, including maps not assumed to fix the identity.

Indeed \(\pi\) acts semisimply on the rational Tate module by [Tate's finite-field endomorphism theorem](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf), and this module detects endomorphisms. Supersingularity makes each \(\alpha_i/\sqrt q\) a root of unity: its complex conjugates have absolute value one by purity; at \(p\) the slopes are all one half and away from \(p\) both numerator and denominator are units. Conversely if \(\pi^m=[a]\), purity gives \(|a|=q^{m/2}\) and all slopes must be one half. In the supersingular case \(D\mid m\) is precisely the condition that all \(\alpha_i^m\) coincide. The common value is real (by conjugation of the eigenvalue multiset) and hence is \(\pm q^{m/2}\). It is integral exactly when \(fm\) is even. Semisimplicity and faithfulness then give \(\pi^m=[\pm q^{m/2}]\) on \(A_0\) itself, and multiplication by that signed integer exists on the abelian scheme. If the generic geometric ring is \(\mathbb Z\), subtract the image of the zero section from any proposed lift. This replaces it by a group homomorphism without changing its reduction, so the scalar criterion is necessary too.

## Exact elliptic table

For elliptic trace \(a_q\) at a supersingular place the preceding minimum is:
 
| Residue size | Trace | Minimum unramified degree for a scalar lift |
|---|---|---:|
| \(q\) square | \(\pm2\sqrt q\) | 1 |
| \(q\) square | \(0\) | 2 |
| \(q\) square | \(\pm\sqrt q\) | 3 |
| \(q\) nonsquare | \(0\) | 2 |
| \(q\) nonsquare, \(p=2\) | \(\pm\sqrt{2q}\) | 4 |
| \(q\) nonsquare, \(p=3\) | \(\pm\sqrt{3q}\) | 6 |

These cases follow without an existence assumption on every trace: if the normalized eigenvalue is \(\zeta=\alpha/\sqrt q\), the trace divided by \(\sqrt q\) is \(\zeta+\zeta^{-1}\). For square \(q\) it is a rational algebraic integer in \([-2,2]\). For nonsquare \(q\), the square \(a_q^2/q\) is an integer in \([0,4]\), and when nonzero its valuation at \(p\) is odd, giving the only special possibilities \(2\) or \(3\). The ratio of the two eigenvalues is \(\zeta^2\); its orders in the six rows are \(1,2,3,2,4,6\). This is compatible with [Waterhouse's elliptic trace classification](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf). A single extension of relative degree 12 therefore suffices for every supersingular elliptic reduction; it is not the individual minimum in general.

## If the elliptic CM is not yet defined locally

There is one useful case where the same minimum applies although geometric endomorphisms are not scalar. Let \(E\) have geometric CM, but assume the local fraction field acts nontrivially on the geometric CM order. Inertia acts trivially on the prime-to-\(p\) Tate module by good reduction, and therefore acts trivially on the order. The nontrivial CM action is unramified quadratic. Specialization is injective on endomorphisms, and residue Frobenius conjugates the reduced CM action by that same involution. For a nonzero trace-zero element \(u\) in the quadratic CM algebra, on the two-dimensional Tate module one has \(\pi u=-u\pi\), with \(u\) invertible. This forces \(\operatorname{tr}\pi=0\), so \(\pi^2=[-q]\) by Cayley–Hamilton and faithfulness. Over the original local field any normalized group lift would have to be scalar, which is impossible for \(\pi\) of trace zero. Thus the least unramified degree for **any** lift is exactly two in this nontrivial-action case. No assertion about the minimal nonscalar lift is made when the CM order is already defined locally.
