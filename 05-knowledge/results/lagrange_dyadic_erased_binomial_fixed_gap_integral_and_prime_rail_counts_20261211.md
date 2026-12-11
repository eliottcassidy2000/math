# Fixed-gap dyadic quotient rails: asymptotics before and after primality

**Proved.** Put Q=2^h, M=LQ with a fixed power of two L≥2. For odd
a≥1 let v_a be the least positive solution to L v_a≡1 mod a, taking
v_1=1. Define the convergent constant

    K(L) = (1/2) sum_(a odd≥1) 1/(a v_a).

The number of ordered geometric corners (a,c) with an integer formal
quotient (M−c)/a is K(L)Q+O_{L,epsilon}(Q^(1/2+epsilon)).
The number whose quotient is a prime above sqrt(M) is

    (2K(L)+o(1)) Q/log Q.

These primes are exactly the primes above sqrt(M) in the gcd of
the proper spacing-Q reads binom(M,kQ), 1≤k<L. In particular the
first fixed-gap constant is K(2)=log 2. In the fixed-gap regime
the number of prime rails tends to infinity with the explicit
asymptotic above; this is not a statement for arbitrary growing
b−h or any prescribed individual quotient rail.

## 1. One residual interval for each quotient

Use the [positive-certificate corner rule](https://github.com/eliottcassidy2000/math/commit/b28521e0ba143eb6e5bfcb3e3d927767b57af077):
the geometric conditions are that a,c are odd and coprime, and
Q=a u+c v is solvable in positive integers. Integrality requires
c≡M mod a. It automatically gives coprimality because M is a
power of two and a is odd. Moreover
c v≡Q mod a is now equivalent to L v≡1 mod a, as Q is a unit.
The smallest possible positive v is v_a, and a larger v can only
make it harder to have positive u. Thus the exact live remainders are

    c odd, c≡M mod a, 1≤c≤floor((Q−a)/v_a).

The condition Q−a rather than Q just says that the integer u is
at least one. These are regularly spaced by 2a, so the count
for fixed a is Q/(2a v_a)+O(1), with an absolute error.
The corresponding integer quotients are precisely the odd
integers in an interval with endpoints differing by O(1) from

    [(M−Q/v_a)/a, M/a].

In particular there is no residual primality congruence at a
fixed a except automatic oddness, and no independence heuristic
is used. The relation Lv_a=1+t a has t≥1 for a>1, yielding
v_a≥a/L.

## 2. Counting the integer rails

Sum the fixed-a counts through A=floor(sqrt(M)). For a>A,
the bound on v_a implies c≪sqrt(M). For each such c, the
number of choices a is at most the divisor count of M−c,
which is O_epsilon(M^epsilon). The missing tail in the series
main term is O(QL/A). Together these yield the uniform integral
bound O_epsilon(M^(1/2+epsilon)) whenever 2≤L≤Q. This gives
the displayed asymptotic at fixed L, and a relative error
o(1) for the integer rail count when L≤Q^(1−eta) for fixed eta>0
since K(L)≥1/2.

At L=2, v_a=(a+1)/2 for all odd a, so
K(2)=sum_(a odd)1/[a(a+1)]=log 2.
For fixed general L the answer also describes the geometry of a
uniform integer corner: a tends to the discrete distribution
Pr(a)=1/(2K(L)a v_a); conditional on a, c/Q tends to the
uniform law on [0,1/v_a]. Equivalently the quotient divided
by Q is then uniform on [(L−1/v_a)/a,L/a]. Tightness follows
from the same series-tail bound.

## 3. Counting the large primes

Hold a fixed. The prime number theorem on its single interval
gives (1/(a v_a)+o(1))Q/log Q primes, all above sqrt(M)
for large Q; the number 2 is outside the interval then.
To sum over a without assuming any uniform prime asymptotic,
split into a≤A_0 fixed, A_0<a≤Q^(1/4), and the rest.
In the middle range, the interval has length comparable
to Q/(a v_a), which is at least a constant multiple of Q^(1/2)
since v_a≤a. The [Brun–Titchmarsh interval bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=12)
bounds its primes by O(Q/(a v_a log Q)); the summable tail
tends to zero after sending A_0 to infinity. For a>Q^(1/4)
one needs no prime estimate at all: up to sqrt(M) the fixed-a
integer bound sums to O_L(Q^(3/4)+sqrt(M)), and above sqrt(M)
the earlier divisor bound applies. This is o(Q/log Q) for
fixed L. Sum the fixed-a main terms.

For p>sqrt(M) the two base-p digits of M determine (a,c)
uniquely by Euclidean division. The record/corner criterion for
spacing-Q Lucas survivors therefore turns the prime-corner count
into the prime count in the erased binomial gcd. At L=2 that
gcd is the single central binomial binom(2Q,Q), giving the
constant 2 log 2 for its large-prime count on the Q/log Q scale.
Comparing to the [full geometric census](https://github.com/eliottcassidy2000/math/commit/65eef8b2fd7e97a1928cb9aa3ccbe24f8e97811c),
the fixed-L integral fraction is asymptotic to pi² K(L)/log² Q;
the large-prime fraction is asymptotic to 2pi² K(L)/log³ Q.
This is a global count in the fixed-gap slice, distinct from the
[fixed-prime-bank local densities](heraclitus_dyadic_rail_candidate_local_sieve_densities_20261211.md).

## 4. A uniform growing-gap prime asymptotic

The fixed-gap prime formula was also obtained independently by
[Kaczynski](https://github.com/eliottcassidy2000/math/commit/7b75c38931165549ba1d1352e96eb3761cc67ad7).
The interval description also reaches uniformly to a growing L:
for any fixed eta>0 and 2≤L≤Q^(13/60−eta), the prime count is

    (1+o_eta(1)) Q sum_(1≤a≤Q, a odd) 1/[a v_a log(M/a)].

Indeed write delta=13/60−eta, choose theta>17/30 and lambda>delta
so close to 17/30 and delta respectively that
1−2lambda>theta(1+delta−lambda). For a≤Q^lambda, an interval
starts at a location comparable to M/a and has length comparable
to Q/(a v_a)≥Q/a². The chosen inequality implies a uniform
short-interval margin: Q/a² ≫ (M/a)^theta, since
Q^(1−theta) L^(−theta) a^(theta−2) is smallest at the upper
limits for both a and L. Apply [Guth–Maynard, Corollary 1.3](https://arxiv.org/html/2405.20552#S1.Thmcor1)
on each interval (partition intervals longer than x^0.99 into
shorter intervals of comparable length, for instance about x^0.9).
The logarithm throughout the interval is log(M/a)+O(1), and
all its primes exceed sqrt(M). Replacing the exact interval
length by Q/(a v_a) incurs total error O(Q^lambda), negligible.

The number of integral corners with a>Q^lambda is
O(QL/Q^lambda)+O_epsilon(M^(1/2+epsilon)): sum the elementary
fixed-a bound up to sqrt M and then use the divisor bound.
It is o(Q/log Q) since lambda>delta. The same elementary
series bound extends the main sum from a≤Q^lambda to a≤Q.
The first term of the weighted sum alone contributes Q/log M,
so the errors are relative o(1). At fixed L the logarithm
can be replaced by log Q in the leading coefficient, recovering
the fixed-gap result. In the growing regime it remains inside
the sum. No endpoint or optimality assertion is made for 13/60.

## Replay

The replay counts integer and prime corners for L=2,4,8,16 through
Q=262144 and checks the surviving primes independently by Lucas
on the smaller rows. For Q=262144, L=2 it gets 181,686 integer
corners and 29,397 distinct quotient primes above sqrt(M).

```js
function inv(L,a){if(a===1)return 1;let x=L%a,y=a,r=1,s=0;while(y){const d=Math.floor(x/y);[x,y]=[y,x-d*y];[r,s]=[s,r-d*s]}if(x!==1)throw Error("inverse");return (r%a+a)%a}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function constant(L,A){let s=0;for(let a=1;a<=A;a+=2)s+=1/(2*a*inv(L,a));return s}
function direct(Q,L){
 let M=L*Q,corners=0,bigPrimes=[];
 const by=new Set;
 for(let a=1;a<Q;a+=2){
  const x=inv(L,a),c0=(M%a)||a,c1=c0%2?c0:c0+a,cap=Math.floor((Q-a)/x);
  const count=c1>cap?0:1+Math.floor((cap-c1)/(2*a));corners+=count;
  for(let c=c1;c<=cap;c+=2*a){
   const p=(M-c)/a;
   if(gcd(a,c)!==1||c*x>=Q||!Number.isInteger(p)||p%2===0)throw Error("corner");
   if(p*p>M&&prime(p)){bigPrimes.push(p);by.add(p);}
  }
 }
 if(by.size!==bigPrimes.length)throw Error("big quotient duplicate");
 // For the smallest registers, independently apply Lucas to every large prime.
 if(Q<=512){
  for(let p=Math.floor(Math.sqrt(M))+1;p<M;p++)if(prime(p)){
   const a=Math.floor(M/p),c=M%p;
   let good=true;
   for(let k=Q;k<M;k+=Q)if(Math.floor(k/p)<=a&&k%p<=c){good=false;break}
   if(good!==by.has(p))throw Error(["Lucas",Q,L,p]);
  }
 }
 return [Q,L,corners,bigPrimes.length,(bigPrimes.length*Math.log(Q)/Q).toFixed(5)];
}
let audit=[];
for(const L of [2,4,8,16])for(const Q of [32,128,512,4096,32768,262144])audit.push(direct(Q,L));
console.log({constant:[2,4,8,16].map(L=>constant(L,1e6)),audit});
```
