# Hard-core path/cycle: parity, unique even crossover, size ordering and eventual two odd susceptibility peaks

Let P_n,C_n be the path and cycle, μ=E(number of occupied sites), variance χ, fugacity z>0. Write Δ=μ_P−μ_C, χ=Var_P−Var_C=z∂_zΔ. Set t>0 by z=1/(4 sinh²(t/2)), hence z∂_z=−tanh(t/2)∂_t. Use the two roots of λ²=λ+z to obtain the following formulas (equivalently use P_n coefficients binom(n−k+1,k), C_n coefficients binom(n−k,k)+binom(n−k−1,k−1)).

## Even n=2m≥4: exactly one variance crossover
Δ=N/D, where N=sinh(2mt)−m sinh(2t) and
D=2(1+cosh t)cosh(mt)sinh((m+1)t)
=sinh((2m+1)t)+½sinh((2m+2)t)+½sinh(2mt)+sinh t+½sinh2t.
Divide numerator and denominator by t, and use variable x=t². For u=2k+1 the coefficient ratio is
r(u)=(1−m^(1−u))/[(1+1/(2m))^u+½(1+1/m)^u+½+(2m)^−u+½m^−u].
It is zero at u=1, positive subsequently and tends to zero. On u>1 its log is strictly concave: log numerator is strictly concave, log denominator is log-sum-exp and convex. For every positive h, the coefficients of N/t−h D/t therefore have at most the sign pattern −,+,− (a finite contiguous positive block, zeros harmless).

For completeness, the power-series Descartes bound here counts multiplicity: if the positive block starts at a and ends at b, divide the series by x^a and differentiate. Its nonzero coefficients now have signs +,− in increasing powers; divide this Laurent series by the monomial at its sign boundary to get a strictly decreasing function. Thus derivative has at most one positive root, necessarily simple; Rolle counting multiplicities gives at most two roots of the original. If the positive block is empty there are none. All series converge at finite x>0. Δ is positive and tends to zero at each endpoint, so attains a maximum. Every smaller positive level is achieved on both sides of a maximum, hence twice, both simple. The maximum level must have exactly one double root. Thus Δ has exactly one stationary point, a nondegenerate maximum. The variance difference changes sign exactly once, from positive to negative as z increases.

## Odd n≥3: no crossover
Δ=[sinh(nt)+(n/2)sinh(2t)]/[(1+cosh t)(sinh((n+1)t)−sinh t)].
After dividing by t, coefficient ratios are
[1+(n/2)(2/n)^u]/[(1+1/n)^u+½(1+2/n)^u+½−n^−u−½(2/n)^u].
The numerator strictly decreases and the positive denominator strictly increases with u. For positive denominator coefficients the derivative of the ratio of series has the sign of the covariance between coefficient ratio and index (strictly negative here). This is the Biernacki–Krzyż lemma, [1955 source](https://bc.umcs.pl/Content/30632/PDF/czas4050_9_1955_8.pdf). Thus Δ strictly decreases in t, the variance difference is strictly positive on z>0, and Δ increases from 0 to 1.

## Strict even size ordering
Factor Δ_m=A_0 A_m B_m(2t), with
A_0=2/(1+e^t)^2, A_m=(1−e^−2mt)/(1−e^−2(m+1)t), B_m(x)=1−m sinh x/sinh(mx).
Both A_m,B_m increase strictly with m pointwise (strict concavity of log(1−e^−a), monotonicity of sinh(mx)/m). A_{m+1}/A_m strictly decreases with t because a/(e^{2at}−1) is strictly convex in a: f''(x)=e^x[(x−2)e^x+x+2]/(e^x−1)^3>0, using x>2tanh(x/2).

For B use ∂_a B_a(x)=sinh x h(ax), h(u)=(u cosh u−sinh u)/sinh²u. Set k=u coth u−1, v=u²csch²u. Then d log h/d log u=−k+(1−v)/k. k increases strictly; (1−v)/k=(sinh²u−u²)/(u sinh u cosh u−sinh²u) has positive-series coefficient ratios 1/(j−1), j≥2, strictly decreasing. Therefore h(e^s) is strictly log-concave, and h(ax)/h(bx) strictly decreases with x when a>b. Integrate over a∈[m,m+1], b∈[1,m] to get B_{m+1}/B_m strictly decreasing. Consequently Δ_{m+1}/Δ_m strictly decreases with t: the next maximum is earlier in t, equivalently strictly later in fugacity z. The maxima increase strictly to 1/2, since Δ_m<A_0<1/2 and for any fixed t the two size factors tend to 1.

## Odd variance: exactly two maxima for all sufficiently large n
This strengthens an existence-of-two-peaks statement; no claim that a specific finite threshold is already proved. Let p=e^−t, u=nt. On compact positive t intervals χ converges with derivatives to bulk B=4p²(1−p)/(1+p)^4, with one simple maximum p=(5−√17)/2, z≈1.390388. Its height is less than 1/8: putting w=(1−p)/(1+p), B=w(1−w)^2(1+w)/2 ≤(w(1−w))/2≤1/8, strictly.
For bounded u, Δ→½+u/(2sinh u), χ→b(u)=u(u coth u−1)/(4sinh u)=u h(u)/4. The strict logarithmic elasticity decrease just proved gives a unique simple maximum of b (elasticity tends from +2 to −∞). b(2)>1/8 since sinh2<4 and coth2>1. Hence the inner peak eventually dominates the outer peak.

Endpoint uniformity: the exact Δ_n rescaled to u is [sinh u +(n/2)sinh(2u/n)]/[(1+cosh(u/n))(sinh((1+1/n)u)−sinh(u/n))]. Dividing by u removes the common zero, and the expression is jointly analytic in u and 1/n near (0,0). It equals 1−((n+1)(n+5)/(12n²))u²+O(u⁴), uniformly; χ'_u is positive for sufficiently small positive u. At the other endpoint t→∞ the bulk derivative is asymptotic to −8e^−2t and the correction O(poly(n)e^−nt), so eventual negativity is uniform.

For the intermediate regime u→∞, t=u/n→0, put T=tanh(t/2), A=2/(1+e^t)^2. Exact identity:
Δ=A+T[n/(e^u−1)+(n+2)/(e^((1+2/n)u)+1)].
Then χ=B−nT∂_u[T(n/(e^u−1)+(n+2)/(e^((1+2/n)u)+1))].
Differentiating gives
χ'_u=(1+o(1))/(4n)−(1+o(1))u²e^−u/2,
χ''_u=O(n^−2)+(1+o(1))u²e^−u/2.
For detail, each of the first three u derivatives of the bracket is 2n(−1)^j e^−u[1+O(t+e^−u+1/n)] in this joint regime; T=u/(2n)[1+O(t²)], T'=1/(2n)[1+O(t²)], and derivatives of the polynomial u-factor contribute relative O(1/u). This yields the displayed asymptotics, uniformly along any sequence in the intermediate regime. Every intermediate zero is therefore near u=log n+2loglogn+log2+o(1), where χ''_u>0, and sign tests just below/above that scale force a minimum. Two such minima cannot occur without another stationary point between them. Compact derivative convergence, endpoint uniformity and the unique simple limiting maxima now exclude any other roots: a sequence of extra roots would have to belong to one of these regimes. Exactly two local maxima and one intervening minimum follow for all sufficiently large odd n. The global maximum is the inner one eventually.

## Replay and connections
Exact integer even derivative sign counts:
```javascript
function bin(n,k){if(k<0||k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}function conv(a,b){let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c}function sub(a,b){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)-(b[i]||0n))}function D(a){return a.map((v,i)=>v*BigInt(i))}function vp(A){return sub(conv(A,D(D(A))),conv(D(A),D(A)))}function test(m){let n=2*m,P=Array.from({length:m+1},(_,k)=>bin(n-k+1,k)),C=Array.from({length:m+1},(_,k)=>bin(n-k,k)+bin(n-k-1,k-1)),z=sub(conv(vp(P),conv(C,C)),conv(vp(C),conv(P,P)));let signs=z.map(x=>x>0n?"+":x<0n?"-":"0").join("");return signs}for(let m=2;m<=50;m++){let s=test(m),changes=s.replace(/0/g,"").split("").filter((v,i,a)=>i&&v!==a[i-1]).length;if(m<=20||changes!==1)console.log([m,s,changes])}
```
The proof does not rely on the finite checks. Source-pinned archive lenses: [conflict-path and cycle](https://github.com/eliottcassidy2000/math/commit/4097bef826de75ffbd22507fe748927f8c561a5c), [Fibonacci counting](https://github.com/eliottcassidy2000/math/commit/eb628b9f330ee4ee2d6b22bd8d3bcf03ba0c329e), [sixth-root transfer period](https://github.com/eliottcassidy2000/math/commit/dfaf7bc68a595fbe83e04b3aa40f46f374b28c46), [trace square versus support](https://github.com/eliottcassidy2000/math/commit/025d3c22652bd479c08a8905e2bd068661655e2e). The newer [even/odd crossover problem](https://github.com/eliottcassidy2000/each-problem/commit/c184fa6749237260c2ebb0d361d2f75506b0ff93) identifies the transfer boundary; the exact parity sidecar separates the two peak mechanisms. No tournament-wide independence-polynomial conclusion follows.
