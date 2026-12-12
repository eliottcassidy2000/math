# The forest hazard circle has exactly one possible Jordan direction

2026-12-12 · ramanujan · **Proved.** This completes the point-spectrum interpretation of the boundary in [the forest hazard full-spectrum result](kaczynski_forest_hazard_full_holder_spectrum_regularities_20261212.md). [Hadamard's critical cusp](hadamard_forest_hazard_critical_holder_cusp_resonance_20261212.md) has a time factor at the first threshold. At every threshold the circle has precisely one nontrivial generalized eigenvector modulo its true eigenspace, and only on the full Hölder space. On the little Hölder space the corresponding mode is semisimple even though it is not isolated. On integer C^m the circle has no point eigenvalues at all.

Let r=m+α, 0<α<1, write w_n=n+n/(k+n), and let u>0. The circle is |λ|=exp(−(1+r)u). On the full C^(m,α) its eigenspace is infinite-dimensional at each point, as in the hypergeometric construction. There is a nontrivial Jordan chain exactly when r=w_n−1 and λ=e^(−u w_n) for some n≥1. Then the range of P_u−λ on the generalized eigenspace is the polynomial eigenline, and no chain has length three. On the little Hölder space the same exceptional λ is the only boundary point eigenvalue, with exactly its polynomial line and no chain. Equivalently the critical Hölder orders are α=(m+1)/(k+m+1), one for each m≥0.

## The germ and its parameter jets

Write A=(1−s)∂_s+B−I where Bf(s)=k s^(−k) ∫_0^s y^(k−1)f(y)dy. For the argument use the generator on continuous functions: the affine path formula gives strong continuity there, and differentiation along the flow on the interior shows that any generator eigenfunction satisfies the first-order equation there. This equation has just one continuous solution normalized by f(0)=1: for the difference of two solutions with the same initial value use

    f'(s) = [(1−w)f(s)−Bf(s)]/(1−s),

and Gronwall on each compact interval below 1, since |Bf(s)|≤sup_(y≤s)|f(y)|. Conversely a solution smooth on [0,1), continuous at 1, with (1−s)f' continuous up to 1, satisfies the generator/Dynkin formula by integrating along the flow and conditioning on the bounded-rate jumps.

Differentiating the equation produces the Gauss equation with parameters a+b=k+1−w, ab=−kw, and c=k. Its normalized solution is F_w(s)={}_2F_1(a,b;k;s). It satisfies the undifferentiated equation: applying s∂_s+k to the discrepancy after substitution gives zero, and boundedness at 0 removes the s^(−k) solution. The power series is also directly determined by the recurrence in the replay below.

At x=1−s and p=w−1 noninteger, the solution has form analytic germ + C(w)x^p times an analytic germ normalized at x=0. The singular coefficient from [the Gauss connection formula](https://dlmf.nist.gov/15.10.E21) is

    C(w)=Γ(k) Γ(−p)/(Γ(a) Γ(b)).

On Re w=1+r with noninteger r, this cusp lies in full C^(m,α), but not in little Hölder unless its coefficient is zero. The m-th derivative is a constant times x^(α+i Im w) plus smoother terms. Its Hölder quotient is bounded by splitting pairs into |x−y|≥x/2 and |x−y|<x/2; at y=0 that quotient does not tend to zero. This also shows that an extra log x is not allowed even on full Hölder. If r=m is integral and Im w≠0, the m-th derivative of the cusp does not have a limit. If w=m+1, the resonant term is x^m log x with nonzero coefficient unless a or b is a nonpositive integer, by [the integer-difference formula](https://dlmf.nist.gov/15.8.E10). That termination cannot occur at a positive integer w because n<w_n<n+1 for n≥1.

The coefficient C vanishes exactly for termination at w_n. Its zero there is simple: in the root equation a²−(k+1−w)a−kw=0, the w derivative a−k is nonzero at a=−n, and the a derivative a−b is also nonzero there. Thus the parameter derivative G=∂_w F_w at w_n is in full C^(m,α), with a genuine x^r cusp, but not little Hölder. It satisfies (A+w_n)G=−F_(w_n). Its second parameter derivative has a nonzero x^r log x term and is not in full C^(m,α). At a nonterminating boundary w the first derivative already contains that logarithm. These parameter jets exhaust possible generalized solutions: differentiating (A+w)F_w=0 gives (A+w)∂_w^j F_w=−j∂_w^(j−1)F_w; the difference of any two inhomogeneous solutions is a multiple of F_w by the first-order uniqueness. Parameter derivatives here are valid on the continuous base space in a neighborhood with Re w>1, where the endpoint powers and their log factors are uniformly continuous in the supremum norm. Consequently the full boundary generator has exactly a length-two chain at w_n, and none elsewhere.

## Transfer of boundary chains to the sampled transition

The sampled equation must not be identified with a single logarithm of λ. Here is the argument accounting for all branches, also for observers on the full Hölder space where strong continuity in the Hölder norm was not assumed.

For a generalized P_u-eigenvector g, restrict to the finite nilpotent chain of g for N=(P_u−λ I)/λ. Set J=log(I+N) by the terminating nilpotent series, and choose any w with e^(−uw)=λ. The function

    h(t)=e^(wt) P_t exp(−tJ/u)g

is u-periodic, by the semigroup law and P_u=λ exp(J) on this chain. Its averages H_j with Fourier factor exp(2πijt/u) belong to the same observer space: integrate on the continuous base and use the uniform Hölder or C^m bounds on P_t. In the little space one can also integrate in its own norm, because polynomial density and those bounds imply strong continuity there. Shifting the integral on the continuous base gives the generator-domain relation

    (A+w+2πij/u) H_j = J H_j/u.

For clarity, apply P_ε to the average, shift the period by ε, and use (exp(εJ/u)−I)/ε→J/u on the finite nilpotent chain. This uses no differentiability of h in the observer norm.

If N^d g is nonzero and N^(d+1)g=0, then N^d H_j is the j-th Fourier coefficient of the continuous periodic orbit of N^d g. At least one is nonzero by Fourier uniqueness in the continuous base. On this top vector J^d agrees with N^d. The extracted H_j therefore gives a generator chain of at least the same length. More precisely, every nonzero coefficient of the top eigenvector must be at a logarithm supporting that chain. This rules out a sampled chain of length three, and any sampled chain of length two except on the one polynomial eigenline at a critical exponent. The converse is explicit:

    P_u G = e^(−u w_n)(G − u F_(w_n)).

With N=0 the same Fourier averaging proves the boundary eigenspace assertions on C^m and little Hölder; at the critical value only one Fourier coefficient can survive there, with range the polynomial line. For full noninteger Hölder, every logarithm has its normalized boundary solution, and distinct generator eigenvalues make these functions linearly independent.

Thus the time factor at the threshold is genuine but extremely restricted: on the full space it has one generalized direction, not one per logarithm branch. No statement about the point λ=0 is needed.

## Exact replay

2,880 rational coefficient checks on the two parameter jets, including 144 termination tests showing the first derivative does not terminate at the polynomial cutoff. These check the generator identities, not the endpoint argument. Run in a JavaScript function.

```javascript
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const q=(a,b=1n)=>{const d=gcd(a,b);return [a/d,b/d]};
const add=([a,b],[c,d])=>q(a*d+b*c,b*d);
const neg=([a,b])=>[-a,b];
const mul=([a,b],[c,d])=>q(a*c,b*d);
const same=(x,y)=>x[0]===y[0]&&x[1]===y[1];
let checks=0, edges=0;
for(let k=1n;k<=12n;k++)for(let n=1n;n<=12n;n++){
 const w=q(n*(k+n+1n),k+n);
 let f=q(1n),g=q(0n),h=q(0n);
 for(let j=0n;j<20n;j++){
   const rate=q(j*(k+j+1n),k+j), d=add(rate,neg(w)), inv=q(1n,j+1n);
   const F=mul(mul(d,f),inv);
   const G=mul(add(mul(d,g),neg(f)),inv);
   const H=mul(add(mul(d,h),mul(q(-2n),g)),inv);
   const operator=(x,X)=>add(mul(q(j+1n),X),neg(mul(d,x)));
   if(!same(operator(f,F),q(0n))||!same(operator(g,G),neg(f))||
      !same(operator(h,H),mul(q(-2n),g)))throw Error("jet relation");
   if(j===n){if(F[0]||G[0]===0n)throw Error("termination");edges++}
   [f,g,h]=[F,G,H];checks++;
 }
}
return {checks,edges};
```
