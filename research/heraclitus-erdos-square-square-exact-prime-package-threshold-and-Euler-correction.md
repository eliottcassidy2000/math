# Critical square/square correlation: exact 151/157 package transition, bounded dual gap, and Euler correction

2026-12-22. Extend [Hadamard's local seam](https://github.com/eliottcassidy2000/math/commit/1eeffa2adabae56ad1b5c198d3373d8fe1c7ec56) and [Littlewood's all-inverse-log primorial law](https://github.com/eliottcassidy2000/each-problem/blob/b13b830abba33cf94667e335c0bef0df000708bb/erdos-367/square-square-critical-cubed-primorial-all-logarithmic-orders.md). We price the actual Euler-factor objective rather than substituting log h early. This is about limiting CRT correlations on fixed offsets; it is not a moving-offset tail transfer.

Let L=log X, Y=L/3, h=v_p(d). The relative local gain over the universal h=0 factor is zero for h=0,1 and for h>=2 is

    g_p(h)=log(J_p(h)/J_p(0)),
    J_p(h)=h-(h-2)/p+2/sqrt(p)-1/p^2,
    J_p(0)=1+2/p+2/p^(3/2)-2/p^2.

Thus log A(d)=log A(1)+sum_p g_p(v_p(d)). The price for exponent h is h log p.

## 1. Exact first package on every prime

The most efficient first positive exponent is

    h_0(p)=2 if p<=151, and 3 if p>=157.

There are no primes between these two. This is the threshold of the initial package in the concave-envelope algorithm below; it does NOT say every optimum at all budgets uses exactly that exponent.

Proof. Write x=p^-1/2, J=ah+b, a=1-x^2, b=2x+2x^2-x^4. The continuous function g(h)/h decreases strictly for h>=3. Indeed its derivative has numerator ha/J-log(J/J0), whose derivative is -h a^2/J^2<0. At h=3 use log t>=2(t-1)/(t+1) for t>=1; it suffices that 2(J3-J0)J3-3a(J3+J0)>0. This polynomial equals
    x(14-5x-28x^2+12x^3+10x^4-5x^5+4x^6-2x^7).
The bracket has all positive Bernstein coefficients on [0,3/4], verified by exact integer arithmetic below; 0<x<=1/sqrt(2)<3/4. The strict inequality also follows from the strict logarithm inequality. It remains only to compare g(2)/2 with g(3)/3. Their ordering is the sign of J2^3-J3^2 J0, which is
    -1+12x+8x^2-30x^3-9x^4+16x^5+10x^7-x^8-6x^9+2x^10-2x^11+x^12.
Its Bernstein signs on [0,3/4] are --+++++++++++, one variation. Substituting x=(3/4)t/(1+t) and multiplying by (1+t)^12 gives ordinary coefficients with those signs, so Descartes' rule gives at most one positive root in the interval. Direct evaluation at 80/1000 and 81/1000 gives negative and positive respectively. Since 1/sqrt(151)>81/1000 and 1/sqrt(157)<80/1000, the comparison is exact. No floating-point root test enters the proof.

## 2. All-budget fractional dual within log 5 of an actual integer

For each p create the first package of cost h_0 log p and gain g_p(h_0); thereafter the single-exponent increments h>h_0 have cost log p and gain g_p(h)-g_p(h-1). Sort all packages by decreasing gain/cost, taking any consistent tie order. The per-prime sequence has decreasing ratios by concavity of log(ah+b) and maximal initial ratio. Thus any prefix is a legitimate integer exponent assignment. For p>=157 the omitted h=2 lies strictly below the line joining (0,0) to (3 log p,g_p(3)), so it cannot improve the upper concave envelope. For p<=151 nothing is omitted except valueless h=1.

For every positive price lambda only finitely many packages exceed it (all first gains bounded and subsequent gains tend to zero). Fill a sorted prefix up to budget L; let its cost be C and gain G, and lambda be the next package's ratio. Fractionally filling only that next package gives the exact Lagrangian upper
    U_g(L)=G+lambda(L-C).
Every integral assignment has gain at most U_g, because each prime's hull is exactly the retained package list. The prefix itself is feasible. Since the first package gain <= log(3+sqrt(2))<log 5 and later increments are smaller, the gap is strictly <log 5:
    G <= max_(d<=X) log(A(d)/A(1)) <= U_g(L) < G+log 5.
This is a constant multiplicative guarantee even at arbitrarily large X, sharper than a PNT-error bound. It does not claim greedy gives the exact optimizer. Sorting with certified comparisons or using any price and all strictly larger packages gives explicit certificates.

For the ideal objective f(0)=f(1)=0, f(h)=log h (h>=2), the entire hull starts with cubic packages, then unit exponent increments log(k/(k-1)), k>=4. Its dual U_f(L) similarly differs from the ideal exact integer maximum F(L)=max sum f(v_p(d)) by <log 3. At price lambda, putting y=exp(log(3)/(3lambda)), all first packages with p<y are selected, and kth increments with p<y^(3 log(k/(k-1))/log3); the budget may be filled fractionally at a tie. This supplies an exact finite prime-sum representation of U_f, retaining all the subleading prime tiers absent from a single cubed primorial.

## 3. The first genuine Euler correction beyond the ideal record

With the same Y=L/3,
    log max_(d<=X) A(d)
      = log A(1)+U_f(L)+(4/3+o(1))*sqrt(Y)/log(Y).
This comparison to the computable ideal dual avoids the prime-number-theorem error in expanding li(Y), which is much larger than the displayed correction.

Proof. Uniformly for h>=2,
    g_p(h)-f(h)=2/(h sqrt p)+O(1/p).
For all h=0,1 it vanishes. The sum of the absolute corrections over any d<=X is O(sqrt(Y)/log Y): for p<=Y sum p^-1/2 by partial summation and PNT; above Y at most L/log Y selected primes each contribute <=Y^-1/2. Likewise the sum of the O(1/p) remainders is O(log log Y) by the usual prime harmonic bound (one can also use an elementary O(log Y) bound without changing the conclusion).

Both an actual maximizing offset and an ideal maximizing offset are therefore within O(sqrt(Y)/log Y)=o(Y/log^2 Y) of the actual maximal log gain. By Littlewood's support rigidity theorem both have weighted distance o(L) from the cubed initial primorial. For any such offset, for fixed epsilon>0, the contribution of p<=epsilon Y to the absolute correction is O(sqrt(epsilon Y)/log(epsilon Y)). The number of mismatched exponents at p>=epsilon Y is o(Y/log Y); each contributes O((epsilon Y)^-1/2). First let Y grow and then let epsilon shrink to zero. It follows that the correction for BOTH maximizers is
    (2/3) sum_(p<=Y) p^-1/2 + o(sqrt(Y)/log Y)
    = (4/3+o(1))*sqrt(Y)/log Y.
Use the ideal maximizer as the lower test and the actual maximizer as the upper test, then replace F(L) by U_f(L), whose error is bounded. No assertion about actual prime patterns or uniform tail thresholds is needed. The second correction to the ideal objective and exact integral ties remain interesting separate tasks.

## Three new archival mechanisms

- [October supersingular divisor-shape / prime-adjunction census](https://github.com/eliottcassidy2000/math/commit/33f9f99615a8cd9fa5f6a0f4309f2335834a0fd6): distinguishes prime-blind divisor exponent shapes from named prime local factors. Here the ideal log h is genuinely prime-blind; the actual Euler perturbation restores named prices and flips the initial shape at 151/157. No modular-curve claim is transported.
- [Integral versus fractional CRT prime budget](https://github.com/eliottcassidy2000/math/commit/b4b9a920bef41f2aa6538f3a4461e5bcb22ed463): shows that the integral price cannot generally be inferred from fractional composition. Here the separable ordered exponents give a special, provably bounded integrality gap.
- [July epsilon-fair Bernstein coefficient slack](https://github.com/eliottcassidy2000/math/commit/ef9879e73629236c19674b582a4046f9b6dff671): retaining the exact coefficient signs in a positive partition-of-unity basis makes the sign/cost certificate rigorous; here the Bernstein variation count and two rational evaluations establish an actual prime threshold, not a numerical crossover.

## Exact and diagnostic replay

The sign certificates use BigInt; the finite gain comparison is only a floating-point diagnostic of the proven inequality, not an independently exact record census. It factors every integer up to one million and compares against the sorted-prefix and dual values at six powers of ten. At X=10^6 the diagnostic maximizing offset is 882000; relative log gain 2.73922268 lies between prefix 2.69021786 and dual 2.79432458. No numerical approximation is used for the theorem.

```js
const C=(n,k)=>{let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x};
function bern(P,a,b){let n=P.length-1,B=Array.from({length:n+1},(_,i)=>C(n,i)).reduce((s,v)=>s*v,1n),vals=[];for(let k=0;k<=n;k++){let x=0n;for(let j=0;j<=k;j++)x+=BigInt(P[j])*BigInt(a)**BigInt(j)*BigInt(b)**BigInt(n-j)*C(k,j)*(B/C(n,j));vals.push(x>0n?1:x<0n?-1:0)}return vals}
let P=[-1,12,8,-30,-9,16,0,10,-1,-6,2,-2,1],Q=[14,-5,-28,12,10,-5,4,-2];
let pSign=a=>P.reduce((s,c,i)=>s+BigInt(c)*BigInt(a)**BigInt(i)*1000n**BigInt(P.length-1-i),0n);if(bern(Q,3,4).some(x=>x!==1)||bern(P,3,4).join()!==[-1,-1,...Array(11).fill(1)].join()||pSign(80)>=0n||pSign(81)<=0n)throw Error("certificate");
function sieve(N){let sp=new Int32Array(N+1),pr=[];for(let i=2;i<=N;i++){if(!sp[i]){sp[i]=i;pr.push(i)}for(let p of pr){if(p>sp[i]||i*p>N)break;sp[i*p]=p}}return {sp,pr}}
function gain(p,h){if(h<2)return 0;return Math.log((h-(h-2)/p+2/Math.sqrt(p)-1/p**2)/(1+2/p+2/p**1.5-2/p**2))}
let {sp,pr}=sieve(1000000),vals=new Float64Array(1000001),best=0,at=1,records=0,rows=[];for(let n=2;n<=1000000;n++){let p=sp[n],h=0,m=n;while(m%p===0){h++;m/=p}vals[n]=vals[m]+gain(p,h);if(vals[n]>best+1e-12){best=vals[n];at=n;records++;}if([10,100,1000,10000,100000,1000000].includes(n))rows.push([n,at,best]);}
let items=[];for(let p of pr){if(p>1000)break;let h0=p<=151?2:3,l=Math.log(p),g=gain(p,h0);items.push([g/(h0*l),h0*l,g,p,h0]);for(let h=h0+1;h<=30;h++){g=gain(p,h)-gain(p,h-1);items.push([g/l,l,g,p,h]);}}items.sort((a,b)=>b[0]-a[0]);for(let row of rows){let [X,at,best]=row,L=Math.log(X),c=0,g=0,i=0;while(c+items[i][1]<=L){c+=items[i][1];g+=items[i][2];i++}let U=g+(L-c)*items[i][0];if(items[i][0]<=Math.log(5)/(2*Math.log(1000))||g>best+1e-10||U<best-1e-10||U-g>=Math.log(5))throw Error("dual");row.push(g,U,items[i][0]);}
console.log({records,rows,bernP:bern(P,3,4),bernQ:bern(Q,3,4)})
```

This is a maximal order result for limiting CRT correlations. Erdős 367 and 935 themselves remain open.
