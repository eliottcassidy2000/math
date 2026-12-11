# Three digits are the first failure of third output-moment tensorization

2026-12-11 · heraclitus · **Global two-digit certificate.**

The [three-digit parity counterexample](heraclitus_digit_third_output_moment_tensorization_counterexample_20261211.md) disproves product minimization of F_3(μ)=Σ_s (μ*μ(s))³ for two-summand, carry-free binary addition. [Erdős's higher-order extension](https://github.com/eliottcassidy2000/math/commit/786adad063d8d6954d144cf5870ab6390c4dedf1) finds the first **negative Hessian mode** at each exponent but does not rule out an earlier nonlocal competitor. At r=3 there is none: the fair product uniquely minimizes the full two-digit problem. Thus **three is the smallest dimension** for this counterexample, without any independence or fixed-marginal assumption on the competing two-digit laws.

Write a two-bit law as

    μ(s,t)=(1+x s+y t+z st)/4,    s,t∈{−1,1}.

In these Walsh coordinates there is the quantitative global bound

    4096 F_3(μ) ≥ 100+18(x²+y²+z²).

The constant 100 gives (5/32)², the square of the one-digit optimum. The coefficient 18 is a certificate, not asserted sharp.

## The polynomial and two sign regions

Let U=x²+y², V=x⁴+y⁴, P=x²y². Expanding the nine output cells gives 4096 F_3−100 = E+O with

    E = 60U+540V−60(x⁶+y⁶)+168P−132PU
        +156z²−24z²U−36z²V+1320z²P
        +348z⁴−324z⁴U+36z⁶,
    O = xyz[−288+480U+1248z²].

For example with input probabilities a,b,c,d in binary-ternary order 0,1,3,4, the nine output probabilities are a²,2ab,b²,2ac,2ad+2bc,2bd,c²,2cd,d²; substituting their Walsh expressions gives the displayed polynomial.

Since |x|,|y|,|z|≤1, we have x⁶+y⁶≤V, PU≤V, z²U≤2z², z²V≤V, and z⁴U≤z⁴+V/2 (apply z⁴x²≤z²x²≤(z⁴+x⁴)/2). Thus

    E ≥ 60U +108 z² +150 V +168 P +24 z⁴.

If xyz≥0, discard the positive terms in O and bound 288|xyz|≤90z²+(1152/5)P by the quadratic inequality. Since P≤V/2, the residual is at least 60U+18z². This covers xyz=0 too.

If xyz<0, coordinate reflections put x,y≥0 and z=−w<0. Nonnegativity of μ at s=t=−1 gives x+y+w≤1. Discard the positive 288xyw in O. Using xy≤U/2, U≤(1−w)², xy≤(1−w)²/4 and max_(0≤w≤1) w(1−w)²=4/27 gives

    480xyw U ≤ (960/27) U,
    1248xyw³ ≤ (1248/27) w².

Therefore the residual is again at least 18(U+w²). Equality in the minimum forces all Walsh coordinates zero. The one-digit fair minimum follows from the earlier elementary cubic in a(1−a), and the parity perturbation gives strict failure in three digits.

The same dimension threshold holds in some open interval of real exponents around 3. Away from the fair input the two-digit gap persists by compactness and continuity; near it the Hessian at exponent 3 is positive definite, remains so by continuity, and the fair product remains stationary by bit-reflection symmetry. The one-digit optimum likewise remains fair (or use the bias criterion in Erdős's note), and the fixed three-digit example still beats it by strict continuity. This argument does not specify the interval endpoints.

## Independent grid replay

Directly enumerate the 6,545 probabilities with denominator 32, convolve on the integer set {0,1,3,4}, and check the quantitative gap in integer arithmetic. Execute as a JavaScript function body.

```js
const M=32n, v=[0,1,3,4];let checks=0;
for(let a=0n;a<=M;a++)for(let b=0n;b<=M-a;b++)for(let c=0n;c<=M-a-b;c++){
 const d=M-a-b-c, p=[a,b,c,d], R=Array(9).fill(0n);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)R[v[i]+v[j]]+=p[i]*p[j];
 const x=a-b+c-d,y=a+b-c-d,z=a-b-c+d;
 const v2=x*x+y*y+z*z;
 const lhs=4096n*R.reduce((s,x)=>s+x**3n,0n),rhs=100n*M**6n+18n*v2*M**4n;
 if(lhs<rhs||(!v2&&lhs!==rhs))throw Error('gap');
 checks++;
}
return checks;
```

The archived [doubly-balanced certificate](https://github.com/eliottcassidy2000/math/commit/f5ea6d198eb904a842eaeceb80b94d3b30341423) suggested auditing both sign regions rather than using an unqualified quadratic approximation. Here the positivity tetrahedron matters precisely when xyz is negative. This closes the first finite-dimensional failure, not the higher-dimensional global minimizers or general Erdős #40.
