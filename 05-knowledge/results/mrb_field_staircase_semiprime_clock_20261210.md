# The MRB field staircase changes at density zero

For the finite MRB sum S_n, put F_n=Q(S_n) and D_n=[F_n:Q]. The [exact degree formula](mrb_exact_partial_sum_degree_20261210.md) implies that F_(n−1)⊆F_n, yet this is an equality for a density-one set of n. An MRB summand can change the number without introducing any new field at all. The number of strict inclusions through X is asymptotic to X log log X/log X, and among those inclusions almost all have degree jump **exactly n**, at n a product of two distinct primes. There are arbitrarily long plateaus. This is about finite algebraic fields, not about the arithmetic nature of the limit.

The conditional distribution of the smaller prime factor is also simple on a double-log scale. If n is chosen uniformly among strict inclusions up to X, and P(n) is its smallest prime factor, then

    log log P(n) / log log X  ⇒  Uniform[0,1].

Counting strict inclusions rather than summands prevents the many no-change steps from overwhelming this distribution.

## Exact jump law

For n≥2 the quotient D_n/D_(n−1) is as follows; all unlisted cases have quotient 1.

| n | Jump |
|---|---:|
| p q, distinct primes | p q |
| p^j q, distinct primes and j≥2 | p |
| p^j, with p∤j and p∤(j−1), or j=1 | p |
| p^j, with j≥2, p∤j and p∣(j−1) | p² |
| p^j with p∣j | 1 |

Indeed the exact p-valuation of D_n is a_p−1_[p∣a_p]+Σ_(q≠p) floor(log_p(n/q)), restricting to the existing primes, with a missing prime's contribution taken as zero. The q≠p term changes precisely at n=p^j q, and exactly once for the specified pair. There are two orientations only when j=1. At a pure p-power, a_p changes from j−1 to j. The indicator adjusts the increments as displayed (the first level is handled separately). The primitive-field identity from the previous note turns a degree plateau into literal **field equality**, not merely equal sizes of unrelated extensions.

For arbitrarily long plateaus, fix L and choose 3L distinct primes, assigning a triple to each i=1,...,L. Solve for n so that all three primes assigned to i divide n+i. The CRT gives a full arithmetic progression of positive starts. Every n+i has at least three distinct prime factors and is outside the jump list. This supplies plateaus of all prescribed lengths without any hypothesis on prime gaps.

## Asymptotic frequency and the small factor clock

The number of integers p^j q≤X with j≥2 and p,q distinct primes is O(X/log X). For p^j≤√X, apply π(X/p^j)≪X/(p^j log X) and sum the convergent reciprocal prime-power series. For p^j>√X, necessarily q≤√X; for each q there are O(√(X/q) log X) nontrivial perfect powers up to X/q. Summing even over all integers q≤√X gives O(X^(3/4) log X). Pure prime powers are also O(X/log X). By the [semiprime case of Landau’s theorem](https://www.rnta.eu/ThirdRNTA/PROC3MSRNTA.pdf#page=49), the number of p q≤X with p<q is asymptotic to X log log X/log X; the prime squares do not affect that main term. This proves the asserted frequency and the conditional exact jump n with probability tending to one.

For the finer clock, fix 0<u<1 and set Y=exp((log X)^u). Count p q≤X with p≤Y and p<q. Its exact number is

    Σ_(p≤Y)(π(X/p)−π(p)).

The subtracted terms are O(Y²)=X^o(1). Uniformly for p≤Y, π(X/p)=(1+o(1))X/(p log X), since log Y=o(log X) and X/Y=X^(1−o(1)). The reciprocal-prime sum up to Y is log log Y+O(1)=u log log X+O(1). Divide by the total jump count; the other types of jumps are negligible. The limit is u, which identifies the uniform law. The result does not assert independence of successive plateaus or any Poisson law for the actual gaps.

## Exact replay from an independent degree formula

~~~js
const N=420, ps=Array.from({length:N-1},(_,i)=>i+2)
  .filter(n=>Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2)
  .every(d=>n%d));
const gcd=(a,b)=>b?gcd(b,a%b):a;
const L=[1n,1n];
for(let n=2;n<=N;n++)L[n]=L[n-1]*BigInt(n)/gcd(L[n-1],BigInt(n));
let last=1n;
for(let n=2;n<=N;n++){
  let D=1n, f=[];
  for(const p of ps){
    if(p>n)break;
    let a=0;for(let x=p;x<=n;x*=p)a++;
    D*=L[Math.floor(n/p)]*(a%p===0?1n:BigInt(p));
    if(n%p===0){let j=0,x=n;while(x%p===0){x/=p;j++;}f.push([p,j]);}
  }
  let J=1n;
  if(f.length===1){
    const [p,j]=f[0];
    if(j%p!==0)J=BigInt(p)**BigInt(j>1&&(j-1)%p===0?2:1);
  } else if(f.length===2){
    const [[p,j],[q,k]]=f;
    if(j===1&&k===1)J=BigInt(n);
    if(j>=2&&k===1)J=BigInt(p);
    if(j===1&&k>=2)J=BigInt(q);
  }
  if(D!==J*last)throw Error([n,D,J,last].join(" "));
  last=D;
}
~~~

## Three archive suggestions that led to the test

- [Acyclic fixed-port walk recurrences](wedge_descent_168_20261029/THEORY.md) track a finite object's allowed transitions rather than re-enumerating the next object. Here list which fractional-exponent coordinate can first change at n.
- [Uniform source return in the tournament metagraph](uniform_return_metagraph_20261111/README.md) preserves a whole state across changed ambient representatives. Here equal degrees of nested fields imply the same entire field across changed partial sums.
- [Reduced-denominator marks in a totient problem](erdos50_reduced_denominator_deficit_20261208.md) distinguish primes present in a raw product from ones surviving cancellation. Here p∣j removes the pure-p^j field jump altogether; primality of the base alone does not determine the surviving increment.
