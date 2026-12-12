# Exact coherent beta tournament compilers have quadratic size above rate one

**Theorem.** For every fixed positive rational noninteger \(k>1\), the optimal number of marked transitive-tournament auxiliaries for exact Beta(k,1) thinning through N active sites, with actual deletion coherence, is \(\Theta_k(N^2)\). There is only one bank, with no independent selector. For \(0<k<1\) the same proof gives \(O_k(N^{2/k})\) (an improvement over the previous \(O_k(N^4)\) when \(k>1/2\)); the quadratic upper bound in the subunit range is not claimed. The integer case stays constant.

This matches [the quadratic endpoint lower bound](./nemenyi_projective_beta_tournament_quadratic_auxiliary_lower_bound_20261212.md) and [Euler's independent derivative proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797046609455409) on the supraunit side. The key is to combine [Lagrange's positive-series total-variation approximation](https://github.com/eliottcassidy2000/math/blob/44fb7f533ed481ff7a716ef60e7df4ffa77a8148/05-knowledge/results/lagrange_tournament_coherent_noninteger_beta_tv_budget_20261212.md) with [the one-bank integer correction](https://github.com/eliottcassidy2000/math/blob/214350165b199814f9bf9c7e86ffa3656c321206/05-knowledge/results/ramanujan_projective_beta_tournament_single_bank_integer_rounding_20261212.md). A closed Bernstein coefficient formula gives the positivity margin that those two pieces do not separately provide.

## An exact positive baseline and its mesh mass

Use L=h−1 auxiliaries, and set M=h−2, the degree of the interior beta density basis. Write \(k=m+\theta\), \(m=\lfloor k\rfloor\), \(0<\theta<1\). The unnormalized density
\[
 f_M(x)=k x^m\sum_{j=0}^{M-m}\frac{(1-\theta)_j}{j!}(1-x)^j
\]
is pointwise below \(f(x)=k x^{k-1}\). Its missing mass is \(O_k(h^{-k})\): integrating the positive omitted terms gives beta integrals whose successive terms are proportional to \(\Gamma(j+1-\theta)/\Gamma(j+m+2)=O_k(j^{-1-k})\). Let \(b_r\) be the coefficients of \(f_M\) in \(B_{r,M}\), and let \(w_{r+1}=b_r/(M+1)\), the weight of Beta(r+1,h−r−1). For \(r<m\) the coefficient is zero; for \(m\le r\le M\), elevation gives
\[
 b_r
 =k\frac{(r)_{\underline m}}{(M)_{\underline m}}\!
 \sum_{j=0}^{M-r}\frac{(1-\theta)_j}{j!}
       \frac{(M-r)_{\underline j}}{(M-m)_{\underline j}}
 =k\frac{(r)_{\underline m}}{(M)_{\underline m}}
       \prod_{i=0}^{M-r-1}\frac{M-m+1-\theta-i}{M-m-i}.
\]
Here the underlines are falling factorials. The first expression counts prescribed successes and failures before degree elevation. The second is terminating [Chu–Vandermonde](https://dlmf.nist.gov/15.4.E24) with upper parameter \(-(M-r)\) and lower parameter \(-(M-m)\); no denominator vanishes before the sum stops. Equivalently the product is \(\Gamma(M-m+2-\theta)\Gamma(r-m+1)/[\Gamma(M-m+1)\Gamma(r-m+2-\theta)]\). Fixed-parameter gamma ratio bounds now give
\[
 w_{r+1}\ \asymp_k\ h^{-1}\big((r+1)/h\big)^{k-1}\quad (r\ge m).
\]
In particular every interval of length d containing a sufficiently large constant number of grid nodes carries baseline mass \(\gtrsim_k d^{\max(1,k)}\), uniformly in its position. For k≥1 use its right half, whose nodes are at least d/2 away from zero and past the finitely many omitted leftmost nodes if hd is sufficiently large. For k<1 each eligible weight is already \(\gtrsim_k h^{-1}\), so it suffices to count nodes.

## Beat the missing mass, rather than the smoothing error

Let p be any real polynomial of degree at most N nonnegative in expectation on each of the h+1 gap laws, including the endpoint atoms. Put \(q=T_hp\), where \(T_h\) is the beta expectation operator that sends \(x^j\) to \((hx)^{\overline j}/h^{\overline j}\) and evaluates endpoints by continuity. The known [uniform beta estimate](https://github.com/eliottcassidy2000/math/blob/8a0c7fc013b7f349c9ebd7ab23e75243949b7bf3/05-knowledge/results/kaczynski_projective_tournament_beta_hazard_polynomial_auxiliary_bound_20261212.md) is \(\|T_h-I\|_{\infty,\deg\le N}\le C N^2/h\), from the beta variance and weighted second-derivative Markov bound. For h a large multiple of N², normalize a nonzero p so \(\|q\|_\infty=1\); then \(\|p\|_\infty\le2\). All grid readings of q are nonnegative. Markov's derivative estimate implies q≥−\(2N^2/h\) on the interval, so q attains +1, and q≥1/2 on an interval of length c/N². The baseline integral \(\int p f_M=\sum w_A q(A/h)\) is a sum of nonnegative terms. Counting just the grid nodes in that interval shows
\[
 \int p f \ \ge\ \int p f_M-2\int(f-f_M)
 \ \ge\ c_k N^{-2\max(1,k)}-C_k h^{-k}.
\]
Thus for \(h\ge C'_k N^{2\max(1,k)/k}\), with a sufficiently large constant, the target is in the real moment cone with positive margin \(\rho_k N^{-2\max(1,k)}\) relative to \(\|q\|_\infty\). For k≥1 the exponent is exactly two. This is the gain: the beta-smoothing error was only used to normalize p. The error that competes with the positive cone margin is the substantially smaller missing mass of the positive series.

## Exact arithmetic and a single coherent bank

Subtract half the margin times a uniform measure on the grid in q coordinates. Its value on any nonnegative grid test is at most half the margin after normalization. By finite-dimensional cone separation the remaining functional still admits nonnegative grid weights. Adding back the uniform part yields a feasible real solution with \(w_A\gtrsim_k N^{-2\max(1,k)}/(h+1)\) at **every** node, including 0,…,N.

For rational \(k=a/b\) in lowest terms, with \(D=(h-1)!\), the desired integer count equations have rows \(\binom{A+j-1}{j}\), with constant row 1, and targets \(D\,h^{\overline j}a/[j!(a+bj)]\). They are integers for \(h-1\ge a+(b-1)N\): the denominator \(a+bj\) for j≥1 occurs in the factorial interval \(j+1,\dots,j+h-1\). As in Ramanujan's construction, the matrix on nodes 0,…,N is unimodular by two Pascal basis changes. Round Dw down and correct the resulting integer error only on those nodes. The error size is at most \((h+1)(h+N)^N\); the inverse matrix, by the cofactor bound, adds a factor at most \(\exp(O(N^2\log(N+2)))\). For h chosen as a sufficiently large multiple of the budget above, factorial D times the positive margin dwarfs this bound (also at h of order N² by increasing its constant). Thus no corrected integer allocation is negative. Normalize by D and allocate permutations of the **same** auxiliary names to gap counts. Their label permutation is independent of the gap lengths, and deleting active vertices changes neither a remaining site's gap nor the label permutation. Thus the rule commutes with actual deletion and realizes all the moments, with no other source of randomness.

## Exact coefficient checks

The replay verifies both the Chu–Vandermonde product and the omitted mass, independently by rational arithmetic. It performs 13,195 checks, for rational fractional parts with denominators 2, 3, and 5.

```js
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a;}
function F(a,b=1n){const g=gcd(a,b);return [a/g,b/g];}
const mul=([a,b],[c,d])=>F(a*c,b*d),add=([a,b],[c,d])=>F(a*d+b*c,b*d);
const divided=(a,b)=>F(BigInt(a),BigInt(b));
const equal=(a,b)=>String(a)===String(b);
let checks=0;
for(const b of [2,3,5])for(let r=1;r<b;r++)for(let m=0;m<5;m++){
  for(let M=m;M<=m+25;M++){
    let total=[0n,1n];
    for(let z=m;z<=M;z++){
      let pref=[1n,1n];for(let i=0;i<m;i++)pref=mul(pref,divided(z-i,M-i));
      pref=mul(pref,divided(m*b+r,b));
      let sum=[1n,1n],term=[1n,1n],prod=[1n,1n];
      for(let j=0;j<M-z;j++){
        term=mul(term,divided((b-r+b*j)*(M-z-j),b*(j+1)*(M-m-j)));
        sum=add(sum,term);
        prod=mul(prod,divided(b*(M-m-j+1)-r,b*(M-m-j)));
      }
      if(!equal(sum,prod))throw Error([b,r,m,M,z]);
      total=add(total,mul(pref,prod));
      checks++;
    }
    let omitted=[1n,1n];
    for(let j=1;j<=M-m+1;j++)omitted=mul(omitted,divided(b*j-r,b*(m+j)));
    if(!equal(add(mul(total,divided(1,M+1)),omitted),[1n,1n]))throw Error(["mass",b,r,m,M]);
    checks++;
  }
}
console.log({checks});
```
