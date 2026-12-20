# Fully spaced fixed confirmations: exact finite-horizon law for every k

[Euler's long-horizon calculation](https://github.com/eliottcassidy2000/math/commit/2ad6321199f694a24f59703a820c28aaba1e245f) optimizes fully spaced probe banks in the limit. There is an exact solution at every finite feasible horizon without assuming stretch locations or counts. This generalizes the central-gap stretch at the [first disjoint boundary](https://github.com/eliottcassidy2000/math/commit/5d0c59687e286360302d05387cfe792f868e844f).

Let \(k\ge r\ge2\). All consecutive physical gaps are constrained to be at least \(\delta>0\), and the observations lie in a horizon \(L\ge(k-1)\delta\). Put \(s=e^{-\delta}\), \(Z=L-(k-1)\delta\), and \(m=\lfloor k/r\rfloor-1\). The optimal coefficient is
\[
 s^{r-1}\left(1+(k-r)(1-s) + m\,[rs-r+1]_+\left(1-e^{-Z/m}\right)\right),
\]
with the final term interpreted as zero for \(m=0\). If \(rs>r-1\) and \(m>0\), split the time surplus equally over \(m\) interior cuts at least \(r\) gap indices apart, e.g. \(r,2r,\dots,mr\). Otherwise the tight grid is optimal.

## Cost concentration for neighboring stretches

Let \(a=r-1\) and \(x_i=e^{-\mathrm{gap}_i}\), \(1\le i\le k-1\). The score is
\[
 U(x)=\sum_{i=1}^{k-a}\prod_{j=i}^{i+a-1}x_j-
       \sum_{i=1}^{k-a-1}\prod_{j=i}^{i+a}x_j.
\]
These are the spanning exponentials of consecutive \(r\)-probe windows less the adjacent hulls. Any other successful span contains a consecutive window.

Suppose two factors \(x_u,x_v<s\), \(u<v\), are within distance \(a\). Fix other factors and write the score as \(C+A x_u+B x_v+D x_ux_v\). Then \(A,B\ge0\). To see \(A\ge0\), match every negative hull containing \(u\) but not \(v\) to the window obtained by deleting the hull's first gap. All these hulls end before \(v\). They cannot start at \(u\), since a hull starting there reaches \(u+a\ge v\); hence the shortened window still contains \(u\), avoids \(v\), and the matching is injective. The omitted factor is at most \(s<1\), so each matched positive coefficient dominates its negative mate after dividing out \(x_u\). The argument for \(B\) is the reflected one.

Now fix \(x_u x_v=P\), which keeps the total stretch and the constraint unchanged. The only varying term is \(A x_u + BP/x_u\), convex on \([P/s,s]\). A maximum is at an endpoint, returning one of the two gaps to \(\delta\) without lowering the score. Pick a finite-horizon optimum with the fewest stretches (compactness holds in the original times). It cannot have stretched gaps at distance less than \(r\).

## Independent retained cuts

With stretches separated by at least \(r\), no monomial contains two of them. Hence the gain is a sum of independent single-gap changes relative to the tight grid. At a cut with at least \(r\) probes on both sides, \(r-1\) windows and \(r\) hulls contain that gap. The gain from lengthening the gap by \(z\ge0\) is therefore
\[
 G(z)=s^{r-1}[rs-r+1](1-e^{-z}).
\]
Near the left boundary, pair every hull crossing the gap to its leftmost window, which still crosses the gap since the gap index is at most \(r-1\); use rightmost windows near the right boundary. Boundary stretches cannot help. If \(rs\le r-1\) then no stretch helps. If \(rs>r-1\), the interior stretch indices lie in \([r,k-r]\), so there are at most \(m=\lfloor k/r\rfloor-1\), attained by the multiples of \(r\). Concavity of \(1-e^{-z}\) gives an equal split of the total surplus across a fixed number of cuts. The sum for that equal split increases with the number of cuts (or insert a zero term and re-equalize), so use all \(m\).

At \(Z\to\infty\) the optimum tends to the known fully spaced long-horizon formula. For \(m>0\) in the split regime the error from its limiting value is exactly \(m\,s^{r-1}(rs-r+1)e^{-Z/m}\). For \(m=1\) this is the first-disjoint finite law after the full grid fits, where unrestricted schedules also have been solved. For larger budgets, the argument does not rule out unrestricted banks containing physical gaps shorter than \(\delta\).

The close-cut argument is a local-to-global comparison of the [marked Schläfli overlap](https://github.com/eliottcassidy2000/math/commit/b22348a81224148955dcaf12e535776fbb1dbbd2) kind: charge named hulls before optimizing across them. Fixing a geometric product recalls the [wired tensor cost seam](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73); selecting only well-separated surviving cuts recalls the [first-hit marked Collatz boundary](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42). Here the convexity argument proves that all nearby stretches can be removed without a score loss.

## Grid check

Tested 612 choices of \((s,r,k,Z)\), comparing every surplus allocation on a finite grid with the formula; also evaluated the exact proposed equal split directly. The proof above is for arbitrary real gaps and does not rely on the grid.

```js
function test(){
let runs=0;
for(const s of [.41,.65,.87])for(let r=2;r<=5;r++)for(let k=r;k<=2*r+4;k++)for(let h=0;h<=5;h++){
 const n=k-1,m=Math.floor(k/r)-1,z=.31*h,x0=Array(n).fill(s),p=x=>x.reduce((a,b)=>a*b,1);
 const score=x=>Array.from({length:k-r+1},(_,i)=>p(x.slice(i,i+r-1))-(i<k-r?p(x.slice(i,i+r)):0)).reduce((a,b)=>a+b,0);
 // Real equal splits need not land on this grid: enumerate only for the upper bound.
 const base=score(x0),g=s**(r-1)*Math.max(0,r*s-r+1);
 const exact=base+(m?g*m*(1-Math.exp(-z/m)):0);
 function walk(i,left){if(i===n){if(score(x0)>exact+1e-10)throw Error([s,r,k,h,x0]);return;}for(let u=0;u<=left;u++){x0[i]=s*Math.exp(-.31*u);walk(i+1,left-u);}}
 walk(0,h);
 if(m&&g>0){const x=Array(n).fill(s);for(let j=1;j<=m;j++)x[j*r-1]*=Math.exp(-z/m);if(Math.abs(score(x)-exact)>1e-10)throw Error('equality');}
 runs++;
}
return runs;
}
console.log(test());
```
