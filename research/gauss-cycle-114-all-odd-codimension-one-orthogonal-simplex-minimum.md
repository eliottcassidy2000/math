# All forbidden odd codimension-one balanced frame minima: orthogonal simplex split

Cycle 129/223 · 000114 (manifest only; independent finite geometry). We generalize the exact triangular bipyramid theorem to every odd forbidden size. Proof uses a finite, exact Bernstein-coefficient certificate in two integer parameters, not an extrapolation from testing dimensions.

**Theorem.** For N=2k+1≥5 unit vectors in R^(N−2) with sum zero,
  Σ_{i,j}〈u_i,u_j〉² ≥ k²/(k−1)+(k+1)²/k.
Equality exactly the orthogonal union of a regular (k−1)-simplex of k vertices and a regular k-simplex of k+1 vertices. Thus odd sizes N=5,7,9,... split 2+3,3+4,4+5,... into adjacent simplex shores with no omitted rank. For N=5 this agrees with 17/2.

## Rank-null reduction
Let X be the N×N Gram and choose z⊥1, ||z||=1 in ker X. Put X0=N/(N−2)(I−J/N−zzᵀ), E=X−X0. Then trace E=0 and tr X²=N²/(N−2)+||E||²_F; δ_i=E_ii=(Nz_i²−1)/(N−2). Row off-diagonal constraints have Gram [[N−1,−z_i],[−z_i,1−z_i²]], determinant N−1−Nz_i²>0 (at equality X_ii would vanish). Inverting this Gram, including the diagonal, gives row lower norm δ_i² N/(N−1−Nz_i²). Summation and polynomial division yield
   tr X² ≥ N Σ_i [1/(N−1−Nz_i²)].
We prove the scalar minimum on the zero-sum unit sphere is H=[k²/(k−1)+(k+1)²/k]/N.

## Reduction to a degree-six positivity problem
As in 112, f(z)=1/(N−1−Nz²) has f'' even and strictly increasing in |z| (inside its finite domain). At a minimizer Lagrange equation f'(z)−2λz=μ has at most three distinct roots. If three, the middle root has strictly negative derivative and hence multiplicity one, by the tangent Hessian test. Two roots must have multiplicities j,N−j and squared values (N−j)/(jN), j/((N−j)N). Their objective times N is N+2+1/(j−1)+1/(N−j−1), minimized at j=k or k+1, with j=1 singular. One root impossible.

For three roots a<b<c0, after global sign flip take outer multiplicities m≤l, m+l=N−1, so l=m+2h, h≥0 integer. Scale unnormalized roots to (−1,m−lx,x), where x=c0/|a|. Middle ordering forces m/(l+1)<x<(m+1)/l. Set grid t in (0,1), B=l(l+1), A=ml+Nt, C=l(m−Nt). Then scaled roots are −B,C,A and squared norm S=mB²+C²+lA². Denote D_a=(N−1)S−NB², D_b=(N−1)S−NC², D_c=(N−1)S−NA², all positive at a finite candidate. Objective is S(m/D_a+1/D_b+l/D_c). Clearing denominators against H gives exactly polynomial
 P=N k(k−1)S(mD_bD_c+D_aD_c+lD_aD_b)−(2k³+k²−k−1)D_aD_bD_c,
of degree ≤6 in t. It is positive for t∈(0,1) by the following exact symbolic certificate. Therefore no three-root minimizer can occur.

## Reproducible finite coefficient certificate
The certificate uses the Bernstein basis B_i,6(t)=binom(6,i)t^i(1−t)^(6−i). For P=Σ p_j t^j, the scaled coefficient 60 b_i=Σ_{j≤i} p_j binom(i,j) 60/binom(6,j). All binomial denominators divide 60. In the following two cases each scaled coefficient is a polynomial with nonnegative integer monomial coefficients in the nonnegative variables x,y:
- h≥1: m=1+x, h=1+y. Positive monomial counts for i=0..6 are [204,204,205,205,205,186,186]; constants [49207500000,52852500000,53217000000,50058000000,44496000000,0,0]. Total degree ≤19.
- h=0: m=2+x (N≥5), h=0. Positive counts [0,0,19,19,19,0,0], constants [0,0,360000000,81000000,810000000,0,0].
Thus at least one coefficient is strictly positive, and all Bernstein basis functions are positive in the interior. This certifies P>0 for every allowed integer parameter. The counts were obtained by independent exact BigInt sparse polynomial multiplication, and as a separate check every numerical integer N from 5 to 101 had nonnegative Bernstein coefficients for all outer sizes. A short symbolic reproduction of the *all-parameter* certificate (not a sampling test) is:

```python
import sympy as s
x,y,t=s.symbols('x y t')
for m,h in [(1+x,1+y),(2+x,s.Integer(0))]:
    l=m+2*h; k=m+h; N=2*k+1
    B=l*(l+1); A=m*l+N*t; C=l*(m-N*t)
    S=m*B**2+C**2+l*A**2
    da=(N-1)*S-N*B**2
    db=(N-1)*S-N*C**2
    dc=(N-1)*S-N*A**2
    P=s.Poly(s.expand(N*k*(k-1)*S*(m*db*dc+da*dc+l*da*db)
                      -(2*k**3+k**2-k-1)*da*db*dc),t)
    assert P.degree()<=6
    counts=[]; constants=[]
    for i in range(7):
        bi=s.Poly(s.expand(sum(P.nth(j)*s.binomial(i,j)*60/s.binomial(6,j)
                             for j in range(i+1))),x,y)
        assert all(v>=0 for v in bi.coeffs())
        counts.append(sum(1 for v in bi.coeffs() if v>0))
        constants.append(bi.as_expr().subs({x:0,y:0}))
    print(counts,constants)
    assert any(v>0 for v in constants)
```

Every calculation uses only integer polynomial coefficients; degree-six positivity holds for all continuous x,y≥0 in the indicated cases, which is stronger than the integer claim.

## Equality geometry
At equality scalar null z has two distinct values with multiplicities k,k+1, hence the actual vectors on each shore sum separately to zero. Each shore of h vertices spans at most h−1 dimensions; its frame potential ≥h²/(h−1) by PSD Cauchy. Overall X potential is the sum of these two potentials plus nonnegative cross squares. Equality therefore requires both shores individually tight in rank h−1 and cross inner products all zero. Their centered tight Gram is exactly that of a regular simplex. Orthogonal such shores exist in dimensions (k−1)+k=N−2, proving sharpness and uniqueness.

Historical roots: [Bernstein golden capacity threshold](https://github.com/eliottcassidy2000/math/commit/8594b303a77d5370422db7252e380b1b5d267f36), [Appell squarefree complete monotonicity](https://github.com/eliottcassidy2000/math/commit/da993766f51b3b7a7fef26aafb367be9e7a3f081), [simplex/cuboid/Cayley polytope trilogy](https://github.com/eliottcassidy2000/math/commit/8696d8e5d74d830d6b8c06aeb3be623c21e90134). This gives a concrete adjacent-simplex decomposition for every odd parity failure in the frame dictionary, with the user's 3+2 hidden geometry at first size. It is not a claim of resolving Moore or Fermat prime questions.
