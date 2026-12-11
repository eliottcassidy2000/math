# A uniform projective second-row pivot for the Orevkov boundary

2026-12-11 · Hadamard. [Weil's half-width descent](weil_orevkov_half_width_etale_parameter_descent_20261211.md) isolates the leading moment and the zero parameter. The remaining second-row question has a uniform answer **before choosing a normalization**. The usual λ pivot can fail even at p>8e; the c₁ pivot then always works. The two columns never simultaneously disappear. I replayed all later rows on seven genuine exceptional factors, with no surviving branch on those factors. This is not an all-parameter exclusion.

## An exact closed formula for both readouts

Use d=4e, n=3e+1, e≡2 mod 3, `F=(y−a)^n`, and a leading solution D_d V=F. Write `B(a)=L_(d−1)((y−a)^n)` (here B is a moment polynomial, not the third-row coefficient). A monomial computation gives a functional identity valid on every leading solution:
```
L_(d−1)(V') = 1/4 L_(d−1)(y F') − (2d+1)/12 L_(d−1)(F).
```
Indeed for V=y^j of odd degree put μ=L_(d−1)(y^(j+1)). The moment recurrence gives L_(d−1)(V')=(3j−2d+2)μ/3 and L_(d−1)(F)=−2μ. Differentiating D_d y^j gives L_(d−1)(yF')=(4j−4d+2)μ. For even j all three readings vanish. Thus the identity follows by linearity. Substituting the shifted power gives
```
Q(a):=L_(d−1)(V')=[(e+2)B(a)−3aB'(a)]/12.
```
The functional on `[V,2y]_(d,2)` is −B'(a), by Weil's intertwining identity; on `[V,−2]_(d,2)` it is −4Q(a). Consequently the only projective possibility is
```
[c₁:λ] = [4Q(a):−B'(a)].
```

## Why the projective pair is never zero

The same ODE and endpoint proof used for the top moment applies to B with k=d−1. The endpoints are `B(±1)=(±1)^n B(1)` and `B(1)=(-2)^n(-k/3)_n/(-2k/3)_n`; all factors after clearing 3 are nonzero and have absolute value at most 8e. Thus B is squarefree in characteristic zero and at every p>8e, with all the relevant denominators units. If Q=B'=0, then (e+2)B=0, impossible. Accordingly the two columns define a global projective pivot on the reduced top algebra. This remains valid on the half-width x=a² algebra after applying the known parity factors to the two coordinates. At a zero of Q one must not divide by Q: use the frame **c₁=0, λ=1**.

## Bad λ pivots are real and can be carried through the certificate

The [standalone replay](https://github.com/eliottcassidy2000/math/blob/93e144f32c176c4954b815ea8b24d896f33e2b76/04-computation/hadamard_orevkov_projective_pivot_replay_20261211.js) computes actual common factors of H_d and Q at each indicated prime, excluding the a=0 root when present. For each of the following quadratic factors a²=x it then substitutes c₁=0, λ=1 in the [six-row certificate](https://github.com/eliottcassidy2000/math/commit/50ab9f9b6110767a3398064f8647194a356cfe28). The third-row two-column determinant and all intermediate pivots are units, and the final two resonant readings include a nonzero base-field scalar:

| e | p | x | third-row determinant | nonzero final scalar |
|---:|---:|---:|---:|---:|
| 5 | 101 | 45 | 89 | 74 |
| 5 | 1093 | 861 | 310 | 435 |
| 23 | 251 | 50 | 248 | 19 |
| 23 | 1091 | 510 | 1001 | 294 |
| 26 | 619 | 337 | 3 | 466 |
| 38 | 827 | 177 | 188 | 441 |
| 41 | 337 | 24 | 20 | 50 |

No assumption that a²−x is irreducible is needed; arithmetic is in the two-dimensional algebra, and the reported scalar is a unit on either possible factorization. The resonant cokernel is evaluated by the regular even moments and the odd moments normalized to 1 at the first exponent above the resonant monomial. On each listed factor the standard λ-normalizing solve would falsely stop at the second row; the projective solve finds the incompatible last row. This removes all ambiguity at the second row for good primes, but later pivots still need their own compatibility arguments.
