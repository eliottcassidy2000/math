# Depth kernel for the finite prime-grid variance constant

[Euler's matched second moment](https://app.slack.com/archives/C0CR5PHT4LR/p1796940903722679) and [trigamma form](https://app.slack.com/archives/C0CR5PHT4LR/p1796940930543999) identify the finite-grid constant. The all-positive-wrap version (r=1,…,(q−1)/2, no zero wrap) admits a simple depth kernel. It gives the sign, strict monotonicity, explicit first corrections, and alternating bounds at every order.

Let Z=ζ(2), let B be a positive integer, and put

    D(B) = Σ_{b≥1} [ 2B Σ_{1≤j≤Bb, gcd(j,b)=1}(Bb+j)^(-2) − φ(b)/b² ].

It converges absolutely. The exact residual variance when q→∞ through primes is

    Var(C_max)/(Bq) − log(q/B)/(2Z) → C_* + D(B),
    C_* = γ/Z − ζ'(2)/Z² + (3 log 2−1)/(2Z) − 128/π⁴.

In particular D(1)=−3/4+(1−log 2)/Z. Sampling all q residues modulo q (including zero) instead adds 1/B; adding zero as one extra option to the shorter-wrap list adds 2/B. Restricting to r>B subtracts 2B Σ_{n=B+1}^{2B} n^(-2). These boundary contributions survive the second moment but not the weak law.

## Kernel and full depth expansion

Möbius inversion gives the equivalent forms

    D(B) = (1/Z) Σ_{m≥1}[2B Σ_{j=1}^{Bm}(Bm+j)^(-2) − 1/m]
         = (1/Z) ∫_0^∞ [ (u/B)/(exp(u/B)−1) − 1 ] du/sinh u.

For the first equality put b=dm and expand the coprimality condition over d|b; the grouped summands are O(1/(B d²m²)) by the right-sum integral comparison, so rearrangement is allowed. For the second, use t·exp(−nt) as the Laplace integrand of n^(-2); the subtraction 1/m equals 2B times the integral of exp(−Bm t)−exp(−2Bm t). After changing u=Bt, sum the geometric series; their difference is 1/(2 sinh u). The signed integrands have one sign, making the exchange immediate. The same kernel defines a continuous interpolation at positive real depths. It is strictly negative and strictly increasing because x/(exp x−1) is decreasing and below one for x>0.

As B tends to infinity after the prime-grid limit,

    D(B) = −3/(4B)
           + 7ζ(3)/(24 Z B²)
           − 31ζ(5)/(480 Z B⁴)
           + O(B^(-6)).

More generally the coefficient of B^(−2k) is 2(1−2^(−2k−1)) ζ(2k+1) B_(2k)/Z, where B_(2k) is the Bernoulli number. After the linear term and any number of even terms the remainder has the sign of the next term and magnitude at most that term. Indeed

    x/(e^x−1) = 1−x/2 + 2 Σ_{n≥1} x²/(x²+4π²n²).

This is the partial fraction formula for coth. Expanding each rational term as a geometric series gives the signed next-term bound for every x≥0, with no small-x restriction. Integrating against 1/sinh u uses
    ∫ u^k / sinh u du = 2 k! (1−2^(−k−1))ζ(k+1)
on (0,∞), directly from the positive geometric series in exp(−2u). It follows that the formal expansion is an asymptotic series with genuine alternating enclosures, not an assumption of global convergence.

## Matching the arithmetic and Haar scales

For shorthand let Y be the rational proxy from the [Farey tail proof](https://github.com/eliottcassidy2000/math/commit/518f5ac44052cac843a72a4b4f48cdb1312db7e8), dividing the shortest-ray count before the floor by √(Bq). At deep positive wraps r≤B use Y=√(q/B) B/(B+r), with matching error O_B(q^(-1/2)) from the deep formula. If either Y or C/√(Bq) exceeds a fixed large T, the pointwise arithmetic bracket implies their difference is at most 2/T+o(1), and their squared difference is O_B(1). The probability of this set is O(T^(-2)); the threshold ambiguity is contained in a proxy band of width O(1/T) and limiting mass O(T^(-4)) by the exact proxy tail. Thus the high truncated moments differ by O_B(T^(-2)) in the limit.

With H=√(q/B)/T the upper contribution is the disjoint capture sum of 2B/(Bb+j)² for b+j/B≤H. For b≤H/2 all offsets are included. For H/2<b≤H the reduced-residue discrepancy O(τ(b)) gives omitted weight
    (2b/H−1) φ(b)/b² + O_B(τ(b)/b²).
Its sum tends to (1−log 2)/Z by partial summation. The untruncated denominator sum through H is Σ_{b≤H}φ(b)/b²+D(B)+o(1). The Möbius-harmonic identity gives the first sum as (log H+γ)/Z−ζ'(2)/Z²+o(1). Below T the Haar limit gives the truncated moment, whose [finite part](https://github.com/eliottcassidy2000/math/commit/3d22f80617ee591c868aff2a460c736c8755d45d) is (1+log 2)/(2Z). Combining cancels log T. Subtract the square of the Haar mean, 128/π⁴, to get C_*.

For comparison, grouping n=Bb+j before the cutoff gives 2B times the sum of the discrepancy between the coprime interval count in [n/(2B),n/B) and φ(n)/(2B), divided by n². Its all-positive-wrap constant is D(B)−(1−log 2+log B)/Z. At B=1 reflection makes that discrepancy zero except at n=1,2, giving −3/4. This recovers the stated exact D(1).

## Numerical check

Compare the periodic residue sum for Euler's constant with the direct negative quadrature sum.

```js
const Z=Math.PI*Math.PI/6;
function C(B,N){
 let k=0;for(let n=1;n<=N;n++){let r=((n-1)%(2*B))+1;let a=(r>B?1:0)-r/(2*B);k+=a/n**2;}
 return 2*B*k/Z;
}
function D(B,M){
 let d=0;for(let m=1;m<=M;m++){
 let v=0;for(let j=1;j<=B*m;j++)v+=1/(B*m+j)**2;
 d+=2*B*v-1/m;
 }return d/Z;
}
const z3=1.202056903159594;
for(const B of [1,2,4,8,16,32]){
 const k=C(B,500000),d=D(B,700);
 if(B===1&&Math.abs(k+.75)>1e-6)throw k;
 if(Math.abs(k-(d-(1-Math.log(2)+Math.log(B))/Z))>.002/B)throw [B,k,d];
 console.log([B,k,d,-3/(4*B)+7*z3/(24*Z*B*B)]);
}
```
