# Powered prime weights open a genuine gap between the two carriers

The [powered-weight tail discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797020104540159) gives a finite total ceiling when alpha>1. Two carrier demands can be impossible **strictly below that ceiling**: prime 3 is an indivisible weight, and past an exact exponent it no longer fits between the two remaining weight totals. This is a failure of continuous allocation, not a change in a one-budget rare-event slope.

Write w_l=(log l)/l^alpha for odd primes, A=sum_l w_l, a=w_3, and T=A-a. Let

    E_alpha = {sum_(l in S) w_l : S a subset of the odd primes}.

On the full-occupancy boundary of the two-carrier model all possible allocations are (s,A-s) with s in E_alpha. The closure of what can meet lower thresholds (u,v) is exactly the condition E_alpha intersects [u,A-v]. Indeed a partial allocation can be completed by assigning inactive primes arbitrarily. Conversely, if a full allocation has strict slack in both coordinates, a finite prefix already meets the demands and defines a reduced CRT progression with positive prime density. Equality on the ceiling is a support statement: no actual prime occupies all odd marks.

There is a unique alpha_* in (2.4,2.5), numerically about 2.40504, defined by

    sum_(l>=5, l prime) (log l/log 3) (3/l)^alpha_* = 1.

The exact support transition is:

* For 1<alpha<=alpha_*, E_alpha=[0,A]; every strictly sub-ceiling pair of lower thresholds is attainable on a positive-density set of primes.
* For alpha_*<alpha<=2.5, E_alpha=[0,T] union [a,A], so the missing interval is exactly (T,a).
* For every alpha>alpha_*, that central gap persists, although further gaps can develop. The full set always consists of finitely many closed intervals for each fixed alpha>1.

In particular the supremum balanced threshold max min(L,R) changes from A/2 to T across alpha_*. For alpha>alpha_*, every common demand in (T,A/2) satisfies the naive continuous allocation bound 2u<A but is impossible for **all** primes. The central gap width is a-T and opens linearly at alpha_*, since its derivative there is minus w_3 times the strictly negative derivative of the displayed ratio.

## Proof of the first gap

For a decreasing positive summable sequence whose every term is no larger than the following tail, its subset sums fill the whole interval. At each step the two subintervals (omit or take the term) overlap and cover the current interval; nested choices give the required series since the tail goes to zero. The prime weights are decreasing for alpha>1.

For q>=25 the [Nagura prime-in-short-interval theorem](https://www.jstage.jst.go.jp/article/pjab1945/28/4/28_4_177/_article/-char/en) lets us choose distinct successive primes q_j<q(6/5)^j. Their combined ratio to w_q is at least the geometric sum 1/((6/5)^alpha-1), which exceeds one throughout alpha<=2.5. For q in {5,7,11,13,17,19,23}, the ratios already exceed one at alpha=2.5 using only primes through {23,23,17,23,23,29,31}, respectively. Each ratio increases as alpha decreases. Thus the tail starting at 5 fills [0,T] throughout that range.

The ratio T/a is continuous and strictly decreasing in alpha>1. The finite sum through 1,000 exceeds 1.004 at alpha=2.4. At alpha=2.5 the same sum is below 0.91, and its missing tail is below 0.003 by integrating log x/x^(5/2) over all integers above 1,000. This brackets the unique root. The exact integer replay below validates the finite inequalities. Adding or omitting the first weight now gives [0,T] union [a,a+T], proving the transition. Even after the tail from 5 develops gaps, including prime 3 gives a sum at least a and excluding it gives a sum at most T, so the central gap never closes. For each fixed alpha>1 the prime number theorem on [q,2q] implies the following tail eventually dominates w_q, so beyond finitely many primes it fills an interval and the full achievement set is a finite union of translates of it.

This is the powered-weight distinction between the [fractional-cover tail](riemann_prime_expensive_budget_hypergraph_fractional_cover_20261211.md), which can make the total weight arbitrarily large at alpha=1, and the bounded regime, where finitely many large indivisible marks directly affect feasibility.

## Integer replay

Use an integer scale D for logarithms and rational powers. The atanh series for log(n/d) with ratio in [1,2] has argument at most 1/3; truncating after 32 terms costs less than one unit in scale D. Every included term is rounded down, so 33 is a safe upper offset. The bisection for (p/q)^(a/b) compares exact integer powers.

```js

const D=10n**18n, M=32;
const divUp=(a,b)=>(a+b-1n)/b;
function core(n,d){ // log(n/d), with 1<=n/d<=2
 const a=n-d,b=n+d;let v=0n;
 for(let j=0;j<M;j++){
   const k=BigInt(2*j+1);
   v+=2n*D*a**k/(k*b**k);
 }
 return [v,v+BigInt(M+1)];
}
const l2=core(2n,1n);
function L(n){
 let d=1n,k=0n;
 while(d*2n<=BigInt(n)){d*=2n;k++;}
 let [a,b]=core(BigInt(n),d);
 return [a+k*l2[0],b+k*l2[1]];
}
function powFloor(p,q,n,d){
 let lo=0n,hi=D+1n,K=D**d*BigInt(p)**n,Q=BigInt(q)**n;
 while(hi-lo>1n){let m=(lo+hi)/2n;if(m**d*Q<=K)lo=m;else hi=m;}return lo;
}
function ratio(p,qs,a,b){
 let [li,ls]=L(p),lo=0n,hi=0n;
 for(const q of qs){const z=powFloor(p,q,a,b),[ci,cs]=L(q);
  lo+=z*ci/ls;hi+=divUp((z+1n)*cs,li);}
 return [lo,hi];
}
const primes=[];for(let p=2;p<=1000;p++)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
const I=primes.filter(q=>q>3),low=ratio(3,I,12n,5n),high=ratio(3,I,5n,2n);
if(low[0]<=D*1004n/1000n||high[1]>=D*91n/100n)throw Error("alpha bracket");
const checks=[[5,23],[7,23],[11,17],[13,23],[17,23],[19,29],[23,31]];
for(const [p,q] of checks)if(ratio(p,primes.filter(l=>l>p&&l<=q),5n,2n)[0]<=D)throw Error([p,q]);
console.log({at24: low.map(String), at25: high.map(String)});

```
