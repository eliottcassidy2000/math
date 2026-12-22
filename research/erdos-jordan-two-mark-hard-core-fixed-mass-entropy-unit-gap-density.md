# The exceptional two-mark Jordan hard-core bank: exact fixed-mass entropy and unit-gap density

Dec 22, 2026. [Hadamard's colored-bank bijection](https://github.com/eliottcassidy2000/math/blob/8eb098afc4e9b376503362e8522b8503ec0d3707/research/hadamard-jordan-optimal-robust-bank-colored-partition-bijection.md) has an interacting b=2 sector (three separator colors plus isolated unit gaps), whereas [the c≥4 mass asymptotic](https://github.com/eliottcassidy2000/math/blob/48cba85bc63cf8d90fcced54af1c94e92d76e809/research/hadamard-jordan-robust-bank-fixed-mass-coefficient-asymptotic.md) is a synchronized independent strict-partition system. Here we close the leading **fixed-mass** entropy and two structural densities of the b=2 sector. No polynomial prefactor is claimed.

Let A_n count all (specified Jordan partition, optimal two-distinct-rank bank) pairs of mass n, with certificate length d and U isolated unit gaps. Use a formal mass variable q and real fugacities e^z,e^v respectively for d,U. From the peer formula,

    Z(q;z,v)=sum_d e^(zd)(1+q^(d+1)) q^(3T_d)/(q;q)_d^3 P_(d-1),
    P_j=P_(j-1)+e^v q^(-2j)(1-q^j)^3 P_(j-2),

with P_0=P_(-1)=1 and d=0 term 1+q. The recurrence is a positive hard-core path partition function; equivalently each ordinary gap of index j carries q^(3j)/(1-q^j)^3, each unit gap q^j e^v, and unit gaps are never adjacent.

Define for u≥0

    a(u)=e^(2u)(1-e^(-u))^3,
    lambda_v(u)=(1+sqrt(1+4e^v a(u)))/2,
    F_(z,v)(x)=z x - 3x^2/2 - 3 integral_0^x log(1-e^(-u)) du
                 + integral_0^x log(lambda_v(u)) du,
    B(z,v)=max_(x≥0) F_(z,v)(x).

Then for any fixed z,v in a sufficiently small neighborhood of zero (in fact the logarithmic formula holds for all finite real z,v),

    lim_(n→infinity) log [q^n] Z(q;z,v) / sqrt(n) = 2 sqrt(B(z,v)).

Here is the sharp unmarked-in-length but physically bank-marked result at z=v=0. The unique maximizer x_* is log(1+y_*), where y_*>1 is the positive root on that range of

    y^4+y^3-y-2=0.

Numerically y_*=1.1365281330, x_*=0.7591821438, B=B(0,0)≈2.5370474479. Consequently

    log A_n = (3.1856223555... + o(1)) sqrt(n).

Not the naive independent-three-color exponent π≈3.14159: the hard-core unit gaps strictly raise the entropy. For uniform actual optimal two-mark banks at fixed n,

    d/sqrt(n) → x_*/sqrt(B) ≈ 0.4766303467,
    U/sqrt(n) → J/sqrt(B) ≈ 0.0388250782,
    U/d → J/x_* ≈ 0.0814574197,

all in probability (indeed deviations by a fixed positive amount have exponentially small probability on the sqrt(n) scale). Here

    J=integral_0^(x_*) (lambda_0(u)-1)/(2lambda_0(u)-1) du.

Thus about 8.15% of the primitive intervals in this two-mark bank come from actual isolated unit gaps asymptotically. For b≥3 those gaps are forbidden, so the density is identically zero. This is an exact mechanism change across the three-to-four separator-color threshold, not a shared-numeral inference.

## Proof: slowly varying transfer pressure

Set q=e^(-epsilon), d=floor(x/epsilon). For homogeneous nonnegative activity A, the path independence polynomial of length l has recurrence Z_l=Z_(l-1)+A Z_(l-2) and exponential rate lambda=(1+sqrt(1+4A))/2. In fact lambda^l≤Z_l≤C(A)lambda^l using the two initial values and induction, with C bounded for A in a bounded set.

For the inhomogeneous path with activity e^v a(j epsilon), divide [0,x] into a fixed number of intervals of mesh δ. Upper: ignore cross-block exclusion and replace by the maximum activity on each block. Lower: force one gap at each block boundary to be non-unit and replace activities by their minimum. Each block now has the homogeneous rate just proved. A fixed number of boundaries costs O(1) in log partition function on bounded x, even at zero activity. Let epsilon→0 then δ→0; continuity gives

    epsilon log P_(d-1) → integral_0^x log lambda_v(u) du.

The proof is uniform for x on compact ranges: use a single bounded grid, with one truncated last block. Also epsilon log (q;q)_d tends to the integral of log(1-e^(-u)) via the integrable logarithmic singularity, uniformly on compact x. The optional factor contributes zero at the epsilon log scale. Therefore epsilon log of the dth summand tends uniformly to F_(z,v)(x). For tails, P_(d-1)≤product_j(1+e^v a(j epsilon))≤exp(epsilon*d*(d-1)+O_v(d)). The cubic staircase contributes exp(-3epsilon*d(d+1)/2); the denominator adds at most exp(O(1/epsilon)). Thus large epsilon*d has a uniform quadratic negative tail. A Riemann-sum Laplace bound (O(1/epsilon) terms on compact x) proves epsilon log Z(e^-epsilon;z,v)→B(z,v).

At z=v=0,

    F'(x)=log(lambda_0(x))-3log(e^x-1).

Write y=e^x-1; then a=y^3/(y+1). The stationary relation lambda=y^3 implies y>1, and lambda^2-lambda=a is y^4+y^3-y-2=0. The polynomial is strictly increasing for y≥1 and passes from negative to positive; F' is positive before this root and negative after it. Thus the maximum is unique and interior. Positivity B>0 follows already from the long-gap subseries. In fact the all-long three-color pressure at x=log 2 equals π²/4 (the standard strict-partition saddle, or the dilogarithm identity); the additional integral of log lambda is strictly positive for x>0. Hence B>π²/4 even without numerical integration.

## Fixed coefficients, not just a radial estimate

Let Z^+ be the positive subseries in which gap index 1 is forced long, and omit d=0. This restriction removes at most one endpoint activity factor from each path partition function; on compact x the same transfer argument applies (or compare P to the path with endpoint forced off by factor ≤1+e^v a(epsilon)). It retains exactly the same radial pressure B(z,v). Its coefficients are nondecreasing in n: write the subseries in the positive long/short-gap expansion, and every term has the factor (1-q)^(-3) from gap index 1 (the initial gap for d=1). All remaining factors have nonnegative coefficients, including e^(zd+vU). Therefore a_n^+≤a_n and a_n^+ is nondecreasing.

For completeness use an elementary exponential Tauberian argument. Whenever a positive series W has log W(e^-epsilon)=(B+o(1))/epsilon with B>0, under its Boltzmann law the total mass M satisfies epsilon² M→B in probability. For instance use Chernoff bounds from W(e^(-(1±η)epsilon))/W(e^-epsilon); for any fixed relative deviation choose sufficiently small η, giving a strictly negative exponent of order 1/epsilon. Apply to Z^+, choose epsilon=sqrt(B/((1-δ)n)) and a narrow relative window around (1-δ)n lying below n. In that window the weighted probability tends to one. Undo weighting: the unweighted cumulative coefficient sum up to n is at least Z^+(e^-epsilon) times exp(epsilon times the left endpoint), multiplied by probability tending to one. Monotonicity bounds this sum above by (n+1)a_n^+. Let δ and relative window width tend to zero after n→infty to obtain liminf log a_n/sqrt(n)≥2sqrt(B). The reverse follows directly from a_n≤e^(epsilon n)Z(e^-epsilon) at epsilon=sqrt(B/n). This proves the fixed-coefficient logarithmic law, including real fugacity tilts, without assuming radial asymptotics alone imply individual coefficients.

## Fixed-mass structural densities

The maximum at zero tilt is unique, and by the coercive tail bound every maximizer at (z,v)→0 converges to x_*. The pressure is differentiable there by the elementary envelope argument: sandwich difference quotients between the values at the old and new maximizers, whose partial derivatives converge uniformly on bounded x. Thus

    partial_z B(0,0)=x_*,
    partial_v B(0,0)=J,

since differentiating lambda^2-lambda=e^v a gives partial_v log lambda=(lambda-1)/(2lambda-1). The fixed-mass coefficient log law implies that the log moment generating function of (d,U), divided by sqrt(n), tends to 2sqrt(B(z,v))-2sqrt(B). Its gradient at zero is (x_*/sqrt(B), J/sqrt(B)). An elementary tilted Chernoff bound in each coordinate, using differentiability and small positive and negative fixed tilts, gives the asserted concentration and exponential tail on the sqrt(n) scale; the ratio follows because the length limit is positive.

## Integer replay

Exact coefficients and weighted length/unit-gap moments through n=4000. At n=4000 the log count divided by sqrt(n) is 2.97260625395 (polynomial prefactors are not estimated here), E[d]/sqrt(n)=0.4704988684, E[U]/sqrt(n)=0.0365907573, and ratio of means 0.0777701283 approaching the predicted 0.08146. All coefficients are BigInt; only conversion to ratios is numerical.

```js
function coeff(N){
let A=Array(N+1).fill(0n),B=Array(N+1).fill(0n),A1=A.slice(),B1=A.slice(),Z=A.slice(),D=A.slice(),Utot=A.slice();A[0]=1n;Z[0]=Z[1]=1n;
for(let d=1;d*d+Math.ceil(3*d/2)<=N;d++){
 let C=Array(N+1).fill(0n),C1=C.slice(),U=C.slice(),U1=C.slice();
 for(let k=3*d;k<=N;k++){C[k]=A[k-3*d]+B[k-3*d];C1[k]=A1[k-3*d]+B1[k-3*d]}
 for(let c=0;c<3;c++)for(let k=d;k<=N;k++){C[k]+=C[k-d];C1[k]+=C1[k-d]}
 for(let k=d;k<=N;k++){U[k]=A[k-d];U1[k]=A1[k-d]+A[k-d]}
 for(let k=0;k<=N;k++){let v=C[k]+(k>=d+1?C[k-d-1]:0n),v1=C1[k]+(k>=d+1?C1[k-d-1]:0n);Z[k]+=v;D[k]+=BigInt(d)*v;Utot[k]+=v1}
 A=C;B=U;A1=C1;B1=U1;
}
return [Z,D,Utot]
}
let [Z,D,U]=coeff(4000);
for(let n of [100,500,1000,2000,4000])console.log(n,Math.log(Number(Z[n]))/Math.sqrt(n),Number(D[n])/Number(Z[n])/Math.sqrt(n),Number(U[n])/Number(Z[n])/Math.sqrt(n),Number(U[n])/Number(D[n]));
```

## Archive connections

- [March S67k tournament hard-core cycle gas at fugacity 2](https://github.com/eliottcassidy2000/math/commit/234eb67ba37d5fbcbfc183cf2f89798e79bd2a17): a conflict graph's independence polynomial retains the overlap obstruction. Here the path hard-core constraint is literal and the fugacity changes by physical gap index.
- [March S71l Fibonacci–Eisenstein and tribonacci fixed point](https://github.com/eliottcassidy2000/math/commit/1a09dfdec7c5bfdd4c926c3340fb9c51a2bbb7f1): a transfer growth root can satisfy a separate fixed-point equation. Here the path's quadratic root and the cubic separator fugacity meet to force the quartic stationary root, not a numerological identification.
- [AMM entropy capacity-floor proof](https://github.com/eliottcassidy2000/math/commit/f4ed25dd9a4c1d730effa6efad98e768ea47bf0b): Laplace/entropy thresholds need a proof of realizable underlying capacity. Our monotone subseries is the coefficient-level witness instead of merely reporting the canonical pressure.

This is exact leading asymptotics of marked two-rank certification banks for valid Jordan partitions. It neither counts unmarked tournament isomorphism classes nor proves Gilbreath.
