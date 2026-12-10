# Exact phase order and rational degeneracy of escaping cosine-gate zeros

Consider F(z)=cos(tz)+A cos(sz), t=s+Δ, with Δ>0 tending to zero, s in a fixed compact positive interval and A in a fixed compact subinterval of (1,∞). Use the [escaping-zero lattice](https://github.com/eliottcassidy2000/math/commit/bd6f93e0ee35b8fb4a6f40f61f1f7fb0ccd0dbe2), with centers z_j^0=(2j+1)π/Δ+iY, where Y=log(A)/Δ. Each upper nonreal zero is uniquely indexed by its nearby center.

For all sufficiently small Δ, there is one real analytic strictly increasing function of x∈[-1,1] such that
`Im z_j = H(cos((2j+1)π k)),     k=2t/Δ.`
Thus the first-order cosine order is the **exact** order, even for rational samples with very close phases. In the irrational case these heights have an exact limiting distribution, the arcsine law pushed forward by H. In a special commensurate case the height width vanishes exactly, and the shared height first moves at *second* exponential order.

## Analytic normal form and monotonicity

Write u=iΔ(z−z_j^0), P=e^(2it z_j^0), D=A²−1, and ρ=e^(−2tY)=|P|. Multiplying F by 2e^(itz) and translating its center yields
`e^u−1 = P e^((k−1)u)(e^u−A²)`.
Its near-zero solution u=u(P) is independent of j and has real Taylor coefficients. Uniformly in the parameter ranges, it is analytic for |P|<c/k and bounded by 1/k there for a sufficiently small fixed c>0. Indeed the logarithm of 1+P e^((k−1)u)(e^u−A²), using the branch at 1, maps |u|≤1/k into itself and contracts there; its derivative is O(k|P|). Uniform iteration furnishes the holomorphic solution and uniqueness. Consequently the coefficients a_n of u satisfy |a_n|≤k^(n−1)/c^n (or the same bound with slightly smaller c). Direct expansion gives
`a₁=−D,       a₂=−D+(k−3/2)D².`

Because Im(z−z_j^0)=−Re(u)/Δ and Re(P^n)=ρ^n T_n(x) for x=cos(arg P), with T_n the Chebyshev polynomial,
`H(x)=Y−Δ^(−1) Σ_{n≥1} a_n ρ^n T_n(x).`
The uniform bound |T_n'|≤n² on [-1,1] shows
`H'(x) = (Dρ/Δ)(1+O(kρ)) > 0.`
Here D is bounded away from zero and kρ tends to zero exponentially. This derivative estimate, rather than an absolute bound on the height error, proves the strict order even arbitrarily close to the extrema. The same series is real analytic on a neighborhood of [-1,1], for instance by the cosine/Chebyshev representation and geometric coefficient decay.

## Exact commensurate height census

If k=m/q in lowest terms, take the q phases θ_j=(2j+1)πm/q modulo 2π. The extreme cosines and the number of distinct heights are:

| Arithmetic case | Lowest cosine | Highest cosine | Number of heights |
|---|---:|---:|---:|
| m even (so q odd) | −cos(π/q) | 1 | (q+1)/2 |
| m odd, q odd | −1 | cos(π/q) | (q+1)/2 |
| m odd, q even | −cos(π/q) | cos(π/q) | q/2 |

The cases q=1 use the same table. For m even the phases are the q-th roots of unity. For m odd they are the midpoints of that uniform grid. Reflection pairs all phases except those exactly at 0 or π, giving both the distinct-height counts and, by applying H, the exact endpoints of the sampled height set. For irrational k, uniform rotation on the circle (or the geometric sum for every nonconstant Fourier mode) yields equidistribution. The support of the limiting height distribution is [H(−1),H(1)], and after applying H inverse its CDF is 1−arccos(x)/π on [-1,1].

In particular when q=2 there are two conjugate phases but only one height. At these phases P=±iρ, the real part of every odd power vanishes; hence the common height is
`Y + [−D+(k−3/2)D²]ρ²/Δ + O(k³ρ⁴/Δ).`
It lies above Y for small Δ, whereas the leading displacement is entirely horizontal. This is a concrete distinction between the overall irrational envelope and the exact commensurate band even at arbitrarily small Δ. No claim about the prime-side sign follows.
