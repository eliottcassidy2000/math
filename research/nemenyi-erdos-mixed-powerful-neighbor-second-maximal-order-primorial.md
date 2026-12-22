# The second maximal-order scale for mixed powerful-neighbor correlations

2026-12-22. **Theorem.** Extends [Hadamard's exact local moment](https://github.com/eliottcassidy2000/math/blob/1eeffa2adabae56ad1b5c198d3373d8fe1c7ec56/research/hadamard-erdos-powerful-neighbor-attraction-prime-power-seam.md) and [Euler's leading mixed maximal order](https://github.com/eliottcassidy2000/math/blob/84bcd2b9015d8cfce8cd193a69711706d1c6661e/research/euler-powerful-neighbor-mixed-maximal-logarithmic-order.md). For square/square the critical maximal-order constant is log(3)/3; in every other case the leading power of X hides a strictly diverging **second** primorial scale, with a different optimal exponent.

Fix 2<=r<=s, (r,s)!=(2,2). Write gamma=1-1/r-1/s>0, delta=min(gamma,1/s), and
```
c = 1[delta=gamma] + 1[delta=1/r] + 1[delta=1/s],
H = s + 1[delta=gamma].
```
For A_(r,s)(d)=the limiting CRT joint-tail ratio from Hadamard, as X->infinity,
```
log max_(1<=d<=X) A_(r,s)(d)
 = gamma log X
   + (c H^(delta-1)/(1-delta) + o(1)) (log X)^(1-delta)/log log X.
```
This optimizes the limiting correlation as a function of offset. It does not transfer to simultaneous moving integer boxes without a uniform-in-offset correlation theorem.

Examples:
| orders | gamma | delta | H | c |
|---|---:|---:|---:|---:|
| 2,3 | 1/6 | 1/6 | 4 | 1 |
| 2,4 | 1/4 | 1/4 | 5 | 2 |
| 3,3 | 1/3 | 1/3 | 4 | 3 |
| 2,5 | 3/10 | 1/5 | 5 | 1 |
| 4,4 | 1/2 | 1/4 | 4 | 2 |

Thus square/cube, cube/cube and fourth/fourth all buy the fourth-power primorial, while square/fourth buys the fifth power. A pure fixed prime depth captures the leading term but misses this growing second term.

## 1. Exact uniform local menu
Use the notation of Hadamard's local law: h=v_p(d), M_r=E W_r, J=E W_r W_s. Normalize away the main power:
```
a_p(h)=J/(M_r M_s p^(gamma h)).
```
For h>=s, the shared valuations t=s,...,h-1 give
```
(1-1/p) sum_(j=1)^(h-s) p^(-gamma j).
```
The both-equal term is 1-2/p; each of the two exclusive tails gives (1-1/p)/(p^(1/r)-1) or (1-1/p)/(p^(1/s)-1). The t<s terms total O(p^(-gamma h)) since each contributes <=1 before normalization. As M_r M_s=1+O_{r,s}(p^-1), uniformly in h>=s,
```
log a_p(h) =
  p^(-1/r)+p^(-1/s)+1[h>s]p^(-gamma)+o(p^(-delta)).
```
All omitted terms (including geometric remainders, quadratic log errors and p^(-gamma s)) are o(p^(-delta)), uniformly. Thus the large-prime menu is:
- h=s: c_0 p^(-delta)+o(p^(-delta)), c_0=1[delta=1/r]+1[delta=1/s].
- h>=s+1: c p^(-delta)+o(p^(-delta)).
- h<s: no positive gain for large p. At h=0 this is Hadamard's suppressed base; at 1<=h<r the moment is bounded; at r<=h<s the only potentially growing tail is O(p^(alpha_r h-1)), smaller than the normalizing p^(gamma h) by p^(h/s-1). The other contributions are bounded there. Hence a_p(h)->0 for every fixed 1<=h<s.

For each fixed prime, sup_h |log a_p(h)| is finite: for h>=s use the convergent normalized geometric sum and positive tail terms; the finite earlier menu introduces no singularities. The product over h=0 is positive and convergent since log a_p(0)=O(p^-2).

## 2. Fractional budget upper bound
The menu ratio c/H is maximal. When delta<gamma, using h=s buys all leading gain. When delta=gamma the only cases are (2,3),(2,4),(3,3); their (s,c_0,c) are (3,0,1),(4,1,2),(3,2,3). In all three c_0/s<c/(s+1). Consequently, defining x_p=min(h/H,1), for every fixed epsilon>0 and every sufficiently large p,
```
log a_p(h) <= (c+epsilon) x_p p^(-delta).
```
For h=0 the log is nonpositive and x_p=0; for h>0 the uniform residual can be absorbed since x_p>=1/H. Each small prime costs only a bounded term uniformly in h.

For d<=X the total fractional budget is sum_p x_p log p <= log X/H, each x_p<=1. The relaxed linear optimization chooses smallest primes first, because the value-to-cost ratio p^(-delta)/log p strictly decreases. The last prime may be fractional. By PNT the last cutoff is Y~log X/H, since theta(Y)~Y and the increment of log p is negligible at that budget. Partial summation gives
```
sum_(p<=Y) p^(-delta) ~ Y^(1-delta)/((1-delta)log Y).
```
Therefore the normalized product is bounded by the claimed second scale with c+epsilon, up to bounded small-prime terms. Also gamma log d<=gamma log X. Send epsilon down to zero.

## 3. Matching lower construction
Take d_0=(product_(p<=Y) p)^H with Y the largest prime cutoff satisfying H theta(Y)<=log X. Multiply by the largest feasible power of 2, so log d=log X+O(1). This only changes one normalized local factor by O(1) in its logarithm, because of the fixed-prime uniform bound. Other selected primes contribute c p^(-delta)+o(p^(-delta)) each. The unselected baseline product has bounded logarithm. Partial summation now gives the matching second term. This proves the two-term maximum without assuming a regularity of the maximizing offset; the lower construction is explicit.

## 4. Archive recombination
- [June S9 LRC primorial-family dip](https://github.com/eliottcassidy2000/math/commit/224832515dd4dd64940cec687bb86330bc0dbfae) explores changing primorial-supported records; here the exponent is chosen by a finite leading efficiency menu, not inferred from the lonely-runner conjecture.
- [Pollock competing solid record critical budget](https://github.com/eliottcassidy2000/math/commit/15f906e496227f8816eef946b8773e51154060ce) uses competing local increments to constrain simultaneous large records. Here the lower exponent option is strictly dominated by a fractional high-option allocation, which makes the whole maximization sharp.
- [Uniform prime-budget crossover](https://github.com/eliottcassidy2000/math/commit/a34d1fa539d337793571bbdffa26596ae2ecb7de) retains prime-summatory mass at a changing scale; here we use a fixed delta but retain the first subpower correction missed by the leading gamma log X. No actual-prime transfer is imported.

## Numerical local check
Floating-point local sanity check (1148 values, not used as proof). At p=1000003 the scaled log increments for the five examples at their predicted H are 1.054384,1.999603,2.975094,1.047734,2.000540, approaching c=1,2,3,1,2.

~~~js
function local(r,s,p,h){let a=1-1/r,b=1-1/s,g=a+b-1,fr=(k,t)=>t>=k?p**((1-1/k)*t):1;
function K(k,h){let v=0;for(let t=h+1;t<k;t++)v+=(1-1/p)*p**(-t);return v+(1-1/p)*p**(-Math.max(k,h+1)/k)/(1-p**(-1/k))}
function M(k){return 1-p**(-k)+(1-1/p)/p/(1-p**(-1/k))}
let J=0;for(let t=0;t<h;t++)J+=(1-1/p)*p**(-t)*fr(r,t)*fr(s,t);
J+=(1-2/p)*p**(-h)*fr(r,h)*fr(s,h)+fr(r,h)*K(s,h)+fr(s,h)*K(r,h);
return Math.log(J/(M(r)*M(s)))-g*h*Math.log(p)}
let data=[],checks=0;for(let r=2;r<=8;r++)for(let s=r;s<=10;s++){if(r===2&&s===2)continue;let g=1-1/r-1/s,d=Math.min(g,1/s),same=(a,b)=>Math.abs(a-b)<1e-10,c=Number(same(d,1/r))+Number(same(d,1/s))+Number(same(d,g)),H=s+Number(same(d,g));for(let p of [101,1009,10007,100003,1000003,1000000007,1000000000039])for(let h of [s,s+1,s+2,s+6]){let y=p**d*local(r,s,p,h);if(!Number.isFinite(y))throw Error("nonfinite");checks++;if(p===1000003&&h===H&&[[2,3],[2,4],[3,3],[2,5],[4,4]].some(z=>z[0]===r&&z[1]===s))data.push({r,s,g,d,c,H,scaled:y})}}console.log({checks,data})
~~~
