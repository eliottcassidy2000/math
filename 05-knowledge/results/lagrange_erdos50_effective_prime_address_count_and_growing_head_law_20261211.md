# An effective prime-address count and a growing independent head for Erdős #50

**Proved.** Write Q_A=prod_(p in A)(p−1) and x_A=sum_(p in A)log(p/(p−1))
for finite prime sets. At large X, let y=floor(c log X log log X) for a
sufficiently small universal c>0, and put epsilon_X=1/(log X log log log X).
Then

    # {A: Q_A≤X} = X + O(X epsilon_X).

Under the uniform distribution on those addresses, the *entire*
prime head A∩[2,y] has total variation distance O(epsilon_X) from
independent Bernoulli(1/p) choices, not just a fixed finite head.
Jointly with Q_A/X, the head is asymptotically independent of a
uniform [0,1] height: the same error holds uniformly for an arbitrary
head event and any initial interval of normalized heights. The log
position x_A has the corresponding effective bounded-Lipschitz
comparison with the log-totient law, also on any such initial height
interval. This gives a rate and a growing register in
[Heraclitus's height law](heraclitus_erdos50_prime_address_height_count_limit_and_critical_windows_20261211.md),
without a Tauberian theorem. It does not decide finite positive
derivatives or shrinking interval coverage for Erdős #50.

## 1. A truncated height with a squarefree sieve

Identify A with the squarefree integer n=prod_(p in A)p.
Distinct sets give distinct x_A by cancellation at their largest
differing prime. Define

    Q_y(A)=Q_A exp(T_y(A)),
    T_y(A)=sum_(p in A,p>y)log(p/(p−1)).

So Q_y uses p−1 on the head and p on the tail, and Q_y≥Q_A.
For a prescribed head H⊂{p≤y}, put R_H=prod_(p in H)(p−1).
The remaining representatives are squarefree integers coprime
to P=prod_(p≤y)p and at most Z/R_H if the truncated cap is Z.

For T≥0 their count is

    T prod_(p≤y)(1−1/p) prod_(p>y)(1−1/p²)
       + O(2^pi(y) sqrt(T)).

For T≥1 use mu²(r)=sum_(a²|r)mu(a), restrict a to (a,P)=1, and
count remaining integers coprime to P by inclusion–exclusion.
The error per a is at most the number of squarefree divisors
of P, and extending the convergent sum of mu(a)/a² costs O(sqrt T).
For T<1 the same bound is immediate. This proof has no error
depending on the magnitude of the primorial itself.

Summing the absolute errors over all heads gives at most
4^pi(y) sqrt(Z). The main terms are Z c_y times the Bernoulli
head distribution, where c_y=prod_(p>y)(1−1/p²). Indeed
prod_(p≤y)(1−1/p)/R_H is exactly the probability of H.
This identity holds for any bounded head function, with the
same summed error.

## 2. Bootstrap the true count and bound the missing tail

Let N(X)=# {A:Q_A≤X} and C(X)=sup_(1≤Z≤X) N(Z)/Z. For fixed
large y, the sets with T_y≤log 2 and Q_A≤Z lie in the truncated
count up to 2Z, which is O_y(Z). The number of other sets is at
most

    (1/log 2) sum_(p>y) log(p/(p−1)) N(Z/(p−1)).

This comes from deleting any specified tail prime, and the
terms with Z/(p−1)<1 count zero. It is at most
C(X)Z/log 2 times a tail of a convergent sum of reciprocal squares.
Choose fixed y so this coefficient of C(X)Z is less than 1/2,
take the supremum, and obtain N(X)≪X elementarily.

The same deletion works for a whole specified subset. Expanding
the exponential as a product of 1+(exp(theta a_p)−1) over chosen
tail primes, with a_p=log(p/(p−1)), gives

    sum_(Q_A≤Z) exp(theta T_y(A))
       ≪ Z prod_(p>y) (1+(exp(theta a_p)−1)/(p−1)).

Take y integral and theta=(y/2) log log y. Since a_p≤1/y
and exp(theta a_p)−1≤theta a_p exp(theta/y), the log product is
O(log log y/sqrt(log y)), using the elementary Chebyshev
bound sum_(p>y)1/(p−1)²≪1/(y log y). Hence, for
delta=4 log y/(y log log y), at most O(Z/y²) addresses of
height at most Z have T_y>delta. The first moment by deletion
is also O(Z/(y log y)). The exponential bound is useful
because the first moment alone loses a square root at the boundary.

## 3. Uniform coupling in head and height

The truncated height-≤Z family is a subset of the true one.
An element of the difference either has T_y>delta or has Q_y in
(Z, exp(delta)Z]. The two estimates above bound the discrepancy by

    O(Z delta + Z/y² + 4^pi(y) sqrt(Z))

uniformly for Z≥1. For all Z≤X the bound remains O(X epsilon_X):
use Chebyshev pi(y)≪y/log y and choose c small enough that
4^pi(y)≤X^(1/4), while delta≍epsilon_X. The factor c_y differs
from 1 by O(1/(y log y)).

Combining this with the truncated head formula and dividing by
N(X), for arbitrary head event B and all 0≤u≤1 gives

    |Pr(Q_A/X≤u, head in B) − u Pr_Bernoulli(B)| ≪ epsilon_X.

The case uX<1 is immediate. This in particular gives the
claimed total variation bound on the head at u=1. For any test
function |F|≤1 of Lipschitz constant at most one on the log
position, replacing x_A by the head sum costs at most the first
tail moment divided by N(X). The same bound applies in the
independent model. Apply the bounded head-function estimate
between the two truncations to get the stated joint comparison.
This controls growing arithmetic observations and macroscopic
height cuts rather than the pointwise derivative.

## Replay

Enumerate finite prime sets at several height cutoffs, verify the
exact deletion count and the inclusion/identity of the truncated
family, and compare its head counts both ways (116,690 address
checks). The analytic error estimate is not inferred from this
finite enumeration.

```js
function primes(n){let bad=new Uint8Array(n+1),a=[];for(let p=2;p<=n;p++)if(!bad[p]){a.push(p);if(p*p<=n)for(let j=p*p;j<=n;j+=p)bad[j]=1}return a}
function count(X,y,truncate,P,cb){
 let n=0;
 function go(i,Q,N,A){n++;if(cb)cb(Q,N,A);
  for(let j=i;j<P.length;j++){const p=P[j],q=truncate&&p>y?p:p-1;
   if(Q*q>X)break;
   go(j+1,Q*q,N*p,[...A,p]);
  }
 }
 go(0,1,1,[]);
 return n;
}
let checks=0;const tab=[];
for(const X of [50,250,1000,6000,16000]){
 const P=primes(X+1);
 for(const y of [3,7,17,37,101]){
  let trueCount=0,sub=0,head=new Map(),tail=0,del=new Map();
  count(X,y,false,P,(Q,N,A)=>{
   trueCount++;const A0=A.filter(p=>p<=y),mask=A0.join(),Qy=Q*A.filter(p=>p>y).reduce((s,p)=>s*p/(p-1),1);
   const modified=A.reduce((s,p)=>s*(p>y?p:p-1),1);
   if(Math.abs(Qy-modified)>1e-6||modified<Q)throw Error("heights");
   if(modified<=X){sub++;head.set(mask,(head.get(mask)||0)+1)}
   for(const p of A)if(p>y){tail+=Math.log1p(1/(p-1));del.set(p,(del.get(p)||0)+1);}
   checks++;
  });
  const T=count(X,y,true,P,(Q,N,A)=>{const h=A.filter(p=>p<=y).join();head.set(h,(head.get(h)||0)-1)});
  if(T!==sub||[...head.values()].some(Boolean))throw Error("head coupling");
  let rhs=0;
  for(const [p,m] of del){
   let n=0;count(Math.floor(X/(p-1)),y,false,P,(Q,N,A)=>{if(!A.includes(p))n++});
   if(n!==m)throw Error("deletion identity");
   rhs+=n*Math.log1p(1/(p-1));
  }
  if(Math.abs(tail-rhs)>1e-8)throw Error("tail aggregate");
  if(y===17)tab.push([X,trueCount,T]);
 }
}
console.log({checks,tab});
```
