# Separate the zero-sign guards in a moving Skolem fold

[The degree-2E quadratic sign bank](https://github.com/eliottcassidy2000/math/blob/582bb14b0f270838ea418d131f16766ddf485ccd/research/skolem-moving-quadratic-sign-cutoff-without-multiplying-guards.md) separates endpoint and interior tests. For **every degree D** in the [normalized moving-reflection chart](https://github.com/eliottcassidy2000/math/blob/deaceeea97a7b364c4a1019d94e22a9729d094f0/research/hardy-skolem-moving-reflection-strip-forced-denominator-factor.md), continuity gives a simpler bank of at most **two** univariate polynomials. Their individual degrees are bounded by
`2E` and `(2D−2)E−aD(D−1)`,
rather than their sum `2DE−aD(D−1)`. Here E bounds the original coefficient degrees and a is the degree of each of the two reduced reflection polynomials. This is a sign-*propagation* bank; it does not decide the pointwise sign from those two signs alone, as the quadratic bank does.

## Proof

Use `P(v)=H(X,v)−Y`, `L=AB` and `λ²=L` from the normalized chart. Keep the two nonzero factors separately:
`U(X,Y)=P(λ)P(−λ)` and `V(X,Y)=disc_v P`.
Generically their union contains the minimum graph, since a minimum occurs at an endpoint or an interior critical point. In particular `U(X,μ(X))V(X,μ(X))=0`, also at exceptional real X by continuity. The endpoint product has X-degree at most 2E. Before normalization the interior discriminant has coefficient degree 2D−2, hence X-degree at most (2D−2)E. The discriminant in u equals that in v times L^(D(D−1)/2), yielding the second bound. For D=1 retain only the endpoint product.

For each factor, divide by its maximal persistent power of Y **separately**, then set Y=0 to obtain its nonzero polynomial u(X) or v(X). On a connected real interval avoiding their roots, continuity implies either μ≡0 or μ has a strict fixed sign. Indeed, if a nonzero sequence of minima converged to zero at an interior point, at least one of the two factors would vanish along an infinite subsequence. On that subsequence division by its persistent power of Y preserves the vanishing, and the limit would be a root of that factor's nonzero constant-in-Y specialization. This is a contradiction. Therefore the largest real root of the two *separate polynomials* suffices for propagation of eventual nonnegativity. Separate root bounds can be applied with separate coefficient heights. This argument does not assume the same endpoint or critical branch wins on the whole interval.

## A cubic chart: two degree-six tests in place of one degree-twelve test

Take B=1+iX, A=1−iX, L=1+X², h₁=h₃=1 and all other h_j and c₀ zero. Then E=3, a=1 and
`H=8v³+(2−6L)v`.
The endpoint guard at Y=0 is `−4L(1+L)²`; the interior guard is `−32(2−6L)³`. Both have degree six and neither has a persistent Y factor. Their product has degree twelve. This example illustrates the degree saving, not a need for both polynomials' real roots to find the true transition.

```python
import sympy as s
X,v,Y=s.symbols("X v Y")
L=1+X**2
P=8*v**3+(2-6*L)*v-Y
U=s.expand(P.subs(v,s.sqrt(L))*P.subs(v,-s.sqrt(L)))
V=s.discriminant(P,v)
assert s.expand(U.subs(Y,0)+4*L*(1+L)**2)==0
assert s.expand(V.subs(Y,0)+32*(2-6*L)**3)==0
assert [s.degree(z.subs(Y,0),X) for z in (U,V,U*V)]==[6,6,12]
```

The transfer is only to the eventually nonnegative cutoff at the [source's persistent-critical-value step](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M15772.lean#L193-L263). It does not establish that the released recurrence has a reflection, nor a new Skolem or absolute-shtuka theorem.
