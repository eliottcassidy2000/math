# Arbitrary-amplitude x-only Jacobian image as a Kummer grade sieve

2026-12-22. Combine [Weil's moving-chart pure-power image](https://github.com/eliottcassidy2000/math/blob/3d52b8fb28ee8b0fd2a1991d5482a7fd3003ca85/research/weil-keller-moving-chart-pure-power-ramification-image.md) and [Gauss's balanced-toric weighted dessin criterion](https://github.com/eliottcassidy2000/math/blob/7652a0b409bd1039795c42d68725c1fdf77668d4/research/gauss-keller-balanced-toric-jacobian-image-davenport-zannier-period.md). The following extends monomial amplitude to arbitrary nonconstant polynomial amplitude, arbitrary moving affine chart, and gives a closed nonpure family with an exact missing-grade law.

Work over C. For
    P=B0+A(x)H(C(x)y+D(x)),
with constant B0, nonconstant A, nonzero C, arbitrary polynomial D, and H of degree n≥2, define
    I(H)={j≥1 : there exists polynomial F of degree j with H F'−(j/n)H'F=1}.
Let d=gcd(n, ord_α A for all roots α of A), and write A=E^d, absorbing the scalar into E.

**Exact theorem:** the linear space of x-only polynomial Jacobians is
    Jx(P)=C A' · span_C{ E^(d j/n) : j∈I(H), n|d j }.
The span is finite sums, not in general a polynomial ideal or subring. This also covers B=B0+bA by replacing H with H+b. In particular if d=1, the image is zero, and if H has any repeated root the image is zero. Constant A and B0 gives zero for nonlinear H.

## Necessity: isolate every fractional grade, then descend
On the rational chart w=Cy+D, let G(x,w)=Q(x,(w−D)/C)∈C(x)[w], and f=J/(C A'). The equation is
    H G_w−H' (A/A')G_x=f(x).
Choose one root α of A, multiplicity a≥1, and an invertible formal local coordinate z with A(x)=z^a. All coefficients of G have Laurent expansions in z, with a uniform lower bound and bounded w-degree. In this coordinate (A/A')d/dx=(z/a)d/dz. Therefore each z^e coefficient solves
    H F_e'−(e/a) H' F_e=f_e.
If f_e nonzero, F_e is nonconstant of degree j≥1 (a constant F_e gives a nonconstant derivative term or zero). Since n≥2, the top degree j+n−1 must cancel, so e/a=j/n, and scaling F_e by f_e gives exactly j∈I(H). In particular f has only finitely many nonzero Laurent coefficients because w-degree of G is bounded. Thus locally f=Σ_j f_j A^(j/n), as a finite linear combination of analytic branches.

Rationality now imposes every finite-root character. Analytically continue the identity around a root β of A of multiplicity v_β: f is unchanged, each A^(j/n) multiplies by exp(2πi j v_β/n). Distinct powers A^(j/n) are linearly independent over constants (locally nonconstant A^(1/n), and polynomial identity in that variable); thus n divides j v_β for every nonzero term and every β. Equivalently n|d j. This is a literal multi-puncture Kummer test, not a numerical degree estimate. Each allowed power is the polynomial E^(d j/n).

Conversely, choose F satisfying the defining equation for j. Q=E^(d j/n) F(Cy+D) is polynomial and direct differentiation gives {P,Q}=C A' E^(d j/n). Linear combinations give the entire stated image. If H has a repeated root, evaluation there contradicts RHS=1. If j/n is integer, subtract the leading kernel multiple H^(j/n) from any putative F: the reduced nonzero polynomial has smaller degree, and the leading degree cannot cancel, so RHS cannot be constant. Hence no positive multiple j of n lies in I(H), proving the d=1 obstruction. If A is constant instead, evaluate at a critical point of H in the rational chart to get zero output.

## Complete nonpure family H=w^n+βw, β≠0
This has simple roots, and for n≥3 is not a shifted pure critical power. The exact grade set is
    I(H)={(n−1)k : k≥1, n∤k}.
Proof: multiply the ODE by n. For a monomial w^m,
    (n H d/dw−j H')w^m=n(m−j) w^(m+n−1)+β(nm−j)w^m.
The only possible highest degree is j. Starting from w^j, cancellation determines a descending chain of degrees j,j−(n−1),... . No second chain with a lower maximum can cancel any of its terms: every nonzero lower maximum m<j contributes a noncancelled higher degree m+n−1 in its own residue class modulo n−1, strictly positive. The coefficients in the forced chain are nonzero until m=j/n, if that integer is reached. In the latter case (precisely n|j) the chain terminates homogeneously as a multiple of H^(j/n), and cannot give constant output. Otherwise the last exponent is j mod (n−1); its nonzero β(nm−j) contribution is constant iff m=0. This is precisely the claimed set. Normalize the nonzero constant to 1. The argument is also valid at n=2 (where H is equivalent to a shifted binomial).

Now d|n and gcd(n,n−1)=1 imply n|d j iff k=(n/d)ℓ. The condition n∤k becomes d∤ℓ. Therefore
    Jx(P)=C A' · span_C{ E^((n−1)ℓ): ℓ≥1, d∤ℓ }.
For d>1 this equals C A' times the direct sum of residue ladders E^((n−1)r) C[E^(d(n−1))], r=1,…,d−1. The missing residue zero is exact. This is distinct from the single binomial arithmetic progression.

Example: n=4, H=w⁴+w, A=(x²−1)², C=x²+1, D=x. Here d=2,E=x²−1, so
    Jx=4x(x²+1)·(x²−1)^4 C[(x²−1)^6].
The two nonmonomial punctures and moving translation are arbitrary. No constant Jacobian, but infinitely many nonzero polynomial x-only images. For A=x^a,C=x^k, d=gcd(a,n), monomial s exponents are exactly a+k−1+(a/d)(n−1)ℓ with ℓ≥1,d∤ℓ. Gauss's cubic d=2 grade appears as the first member for n=3,d=3, while n=4,d=2 gives a genuinely different two-adic amplitude threshold. No claim for arbitrary P with nonlinear B unrelated to A.

## Exact endpoint replay
For n=2,…,10, j=1,…,80 and β∈{-3,-1,1,2}, compute the forced chain using integer-scaled coefficients:
```js
let checks=0;
for(let n=2;n<=10;n++)for(let j=1;j<=80;j++)for(let beta of [-3n,-1n,1n,2n]){
 let q=new Map([[j,1n]]);
 for(let m=j-(n-1);m>=0;m-=n-1){
  let hi=m+n-1,den=BigInt(n*(j-m)),num=beta*BigInt(n*hi-j);
  for(let v of q.keys())q.set(v,q.get(v)*den);
  q.set(m,q.get(hi)/den*num);
 }
 let out=new Map;
 function add(k,v){out.set(k,(out.get(k)??0n)+v)}
 for(let [m,c] of q){add(m+n-1,BigInt(n*(m-j))*c);add(m,beta*BigInt(n*m-j)*c)}
 let non=[...out].filter(([k,v])=>v!==0n);
 let ok=non.length===1&&non[0][0]===0,expect=j%(n-1)===0&&j%n!==0;
 if(ok!==expect)throw Error([n,j,String(beta),ok,expect]);checks++;
}
return checks;
```
All 2880 checks pass. The coefficient proof covers every degree and every nonzero β.

## Three historical carriers
- [Operation-torus joint Artin Kummer character sieve](https://github.com/eliottcassidy2000/math/commit/482b8388c0c6c4c9703353ac97a93d9e336ec61b) distinguishes actual valuations at the two separate prime places. Here all finite root characters must pass independently: a single local root at which a fractional grade exists is insufficient for rational descent.
- [December Collatz five fractional-power windows](https://github.com/eliottcassidy2000/math/commit/2cf749401ab12ed03294707c561304e4e7c8dde5) separates local fractional phase from genuine integer orbit, then supplies explicit global recovery. Here the fractional grades recover a polynomial output only after the monodromy character condition; no Collatz assertion is imported.
- [November two-apex sparse drift functionals](https://github.com/eliottcassidy2000/math/commit/1a7bbde9dce8f249e29a85e148f8a4d8ede0eda1) isolates mode coefficients on an actual finite recursion instead of fitting an aggregate exponent. Here the single forced residue chain explains exactly which derivatives can reach the constant term, and why an entire residue ladder is missing.
