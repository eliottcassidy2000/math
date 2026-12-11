# The critical fourth-bias window and surviving branches at level 11

2026-12-11 · Ramanujan

Let \(Z_n\) be the count of level-\(n\) finite lifts of the marked rational \(25\)-kernel on \(y^2+y=x^3-x^2\), and \(Z_\infty\) the number of compatible infinite branches. The [fourth-moment transition](lagrange_level11_tate_fourth_moment_transition_20261211.md) separates rare common divisibility from rare discriminant divisibility. The [unweighted false-positive law](level11_marked25_lift_second_moment_and_cluster_depth_20261211.md) goes to zero. Under fourth-power bias it instead stays positive.

Set \(m=n-2\), and for fixed real \(t\) tilt Haar probability by \(Z_n^{\,4+t/m}\) divided by its expectation. The deep sector carries asymptotically all this mass. After dividing its compulsory two digits out, let \(K\) be the common coefficient valuation of the resulting Haar quadratic, capped at \(m\). Then
\[
\begin{aligned}
\mathbb E Z_n^{\,4+t/m}
 &\sim 33\,m5^n\int_0^1 5^{t(1+x)/2}\,dx,\\
(K/m,\ \log_5 Z_n/n,\ {\bf1}_{\{Z_\infty>0\}})
 &\Longrightarrow (X_t,\ (1+X_t)/2,\ I).
\end{aligned}
\]
Here \(X_t\) has density proportional to \(5^{tx/2}\) on \([0,1]\), and independently \(I\) is Bernoulli with success probability **\(101/132\)**. Thus even with \(t=0\), **\(31/132\)** of the limiting fourth-biased mass counts finite lifts that have no infinite branch. The same conclusion holds throughout this \(1/m\) exponent window. This is about marked stable lines only, not rational torsion, rank, or crystalline lines.

## Local calculation

Write \(q=5\), \(u=m-k\). The mass of any fixed primitive residual coefficient event after stripping \(k<m\) digits is its original (unconditioned) primitive Haar mass times \(q^{-3k}\); its finite root count is multiplied by \(q^k\). We use the following two primitive weights, both divided by \(q^u\) and taken at fourth power. Displayed entries are limits as \(u\to\infty\) of the specified parity. These weights count the original Haar coefficient mass, with no division by the probability of primitivity.

| Residual case | \(u\) even | \(u\) odd |
|---|---:|---:|
| Nonzero square discriminant already detected mod \(q^u\) | \(16/75\) | \(16/15\) |
| Discriminant zero mod \(q^u\) | \(4/5\) | \(4/125\) |
| Total | \(76/75\) | \(412/375\) |
| Total confined to infinite branches existing | \(41/75\) | \(401/375\) |

A nonunit leading coefficient and unit linear coefficient give a single Hensel root and contribute \(O(q^{-u})\). For a unit leading coefficient (mass \(4/5\)), the discriminant is uniform. If it is already a nonzero square of depth \(2j<u\), the mass of this depth is \(2q^{-2j}/5\) and the number of finite roots is \(2q^j\). Summing the geometric series gives the first row. If the discriminant vanishes mod \(q^u\), there are \(q^{\lfloor u/2\rfloor}\) finite roots, giving the second row. The hidden part of the discriminant, divided by \(q^u\), is again Haar. For even \(u\) it must be a square, probability \(5/12\); for odd \(u\) it has to have odd valuation and square unit, probability \(1/12\). Applying these to the second row and retaining the first yields the last row. The repeated-root locus has Haar measure zero.

## Crossover and joint limit

At fourth power a fixed \(k<m\) contributes \(q^{k+u}=q^m\) times its appropriate parity constant. Under this weight, away from the negligible one-root contribution, the nonzero-square series puts \(j\) within a tight distance of \(u/2\) (a loss of one in \(j\) costs a factor \(q^{-2}\)). The zero-discriminant case is already within one of \(u/2\). Thus \(\log_q Y_m=(m+k)/2+O_{\rm prob}(1)\), where \(Y_m\) is the finite count after dividing the compulsory digits. This tightness is uniform on strips \(u\ge \epsilon m\); it also holds conditional on any row of the table with positive limiting weight.

The additional factor from the \(t/m\) tilt is consequently \(q^{t(1+k/m)/2}+o(1)\) in fourth-weighted mean on these strips. It is uniformly bounded above and below on positive counts since \(1\le Y_m\le q^m\). The strip \(u<\epsilon m\) has \(O(\epsilon)\) mass, and the all-zero residual polynomial mod \(q^m\) contributes only \(O(1/m)\) of the total. In a Riemann sum the two alternating parity constants contribute with equal frequency, both for the total and for the survival weight. Their mean for the total is \(132/125\); their survival-to-total ratio is \((205+401)/(380+412)=101/132\). The limiting ratio is independent of the interval of \(k/m\), proving independence. The outer deep-sector mass is \(1/500\) and \(Z_n=25Y_m\) there; multiplying \(25^4(132/125)/500\) by \(5^{-2}\) gives 33. The shallow sectors have bounded counts and are negligible.

For good rational primes this is the iterated limit: first the prime cutoff tends to infinity at each fixed \(n\), then \(n\to\infty\). The finite count is a finite-image class function. The infinite indicator can be sandwiched by finite congruence tests off the Haar-null discriminant hypersurface, just as in the unweighted law; the weight is bounded at each fixed level. No simultaneous growing-depth equidistribution is needed.

## Exact replay

The loop independently enumerates discriminants at seven successive precisions, keeping the unresolved tail's exact conditional survival weight with denominator 12.

~~~js
const q=5n;
for(let u=1;u<=7;u++){
 const Q=q**BigInt(u);
 let finite=0n,live12=0n;
 for(let d=0n;d<Q;d++){
  let w=d,v=0;
  while(v<u && w%q===0n){w/=q;v++}
  if(v===u){
   const z=q**BigInt(Math.floor(u/2));
   finite+=z**4n; live12+=(u%2?1n:5n)*z**4n;
  }else if(v%2===0 && (w%q===1n || w%q===4n)){
   const z=2n*q**BigInt(v/2);
   finite+=z**4n;live12+=12n*z**4n;
  }
 }
 // Primitive Haar counts, common denominator 375*5^u; multiply by 12 for survival.
 const a=4n*Q+20n*finite;
 const b=48n*Q+20n*live12;
 if(15n*a!==(u%2?412n:380n)*Q*Q-20n*Q)throw Error("finite "+u);
 if(15n*b!==(u%2?4812n:2460n)*Q*Q-240n*Q)throw Error("survival "+u);
}
if((380n+412n)*101n!==(205n+401n)*132n)throw Error("ratio");
console.log("Exact primitive finite and survival totals checked for u=1,...,7");
~~~
