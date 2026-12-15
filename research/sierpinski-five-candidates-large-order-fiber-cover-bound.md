# Every finite cover of any smaller Sierpiński candidate needs at least 100,003 non-smooth orders

A finite fixed-prime cover for k means a finite list of primes such that at least one divides k·2^n+1 for every positive n. This is stronger than compositeness of every single term, and the argument does not presume every Sierpiński number has such a cover. The five smaller candidates from [PrimeGrid](https://primegrid.com/forum_thread.php?id=13913) are still not eliminated.

## One missing address forces an entire thin-cover budget

Let d_p=ord_p(2), and let P be a common period of a proposed covering bank. A signed integer e names an exponent address modulo P; the available primes at it divide N=k·2^e+1 for e≥0 and N=k+2^{-e} for e<0. In particular any prime that hits this address is an actual divisor of N. For any divisor W of P, now look at the full fiber n≡e mod W. A prime p of order d_p either misses the fiber or hits a fraction exactly gcd(d_p,W)/d_p of it. This follows by taking uniform n in the fiber modulo P and solving the one linear congruence W j ≡ r_p−e mod d_p.

Suppose a prime in a selected 'cheap' class always has d_p|W, and none of those cheap primes divide N. Then the whole fiber is missed by the cheap class, not just its center. If the other primes each have ratio d_p/gcd(d_p,W) at least D, at least D distinct other primes are required to cover that fiber. Equality requires all their ratios to equal D and their hit subsets in the fiber to be pairwise disjoint. These are exact union bounds on a finite marked fiber, not a random-divisibility model.

### Apply the full fiber to Gauss's five smoothness certificates

[Gauss's exact gcd certificates](https://github.com/eliottcassidy2000/math/blob/688ae9b19774450a91d7990daf4bacfcd92139c7/research/gauss_sierpinski_78557_order_and_smooth_period_barriers_20261213.md) use e=68,190,607,130,531 respectively and show no prime dividing the five witness terms has 100,000-smooth doubling order. Use the 100,000-smooth part of P for W, with its full exponents. Every prime with smooth order misses the fiber. For another prime the surviving relative order has a prime divisor beyond 100,000 and is at least 100,003. Thus **at least 100,003 distinct primes with non-100,000-smooth doubling order** are needed for any finite cover of each candidate, including 67,607. The earlier argument detected one such order (and gave a different three-prime bound for orders above one million); the new step is to preserve the address when lifting all the omitted coordinates together. No new factorization of those five witness terms is needed.

### Four uniquely forced prime addresses, and a much sharper bound for one candidate

A signed witness can also use a negative exponent e=−m where N=k+2^m is prime. Every finite cover must contain that *particular* prime p. Take a prime r dividing its order d and let W be the prime-to-r part of P. No prime with prime-to-r order can hit the address, because the only divisor of N is p. Every other prime that can hit the fiber has a relative order that is a positive power of r. Consequently the bank needs at least r distinct primes whose orders are divisible by r. The following actual signed primes yield:

    k       m    p          d=ord_p(2)     largest prime divisor r
    21181  28    268456637  268456636      9587737
    22699  26     67131563   67131562         1429
    24737  17       155809      77904          541
    55459  14        71843      71842         2113

For 21181 this yields **at least 9,587,737 distinct covering primes in the single progression 1 mod 9,587,737**. For the other three rows the new congruence-specific bounds coexist with, not replace, the stronger total smoothness bound above. If r^a divides d, one may also take W retaining only r^(a−1) from P: at least r primes must then have order divisible by r^a. More generally retaining any threshold v<a yields at least r with order divisible by r^(v+1).

A simple unconditional size consequence: since every odd prime in 1 mod r for odd r lies in 1 mod 2r, r distinct such primes require at least one as large as 2r²+1. The common period must contain r. These bounds do not rule out covers with unbounded size or primes and are not prime witnesses at positive exponent. A negative-exponent prime is **forced into every possible cover**, not a positive-exponent prime term.

## Replay of the small exact part

```js
const data=[[21181n,28n,268456637n,268456636n,9587737n],
 [22699n,26n,67131563n,67131562n,1429n],
 [24737n,17n,155809n,77904n,541n],
 [55459n,14n,71843n,71842n,2113n]];
function fs(n){const a=[];for(let d=2n;d*d<=n;d++)if(n%d===0n){
 a.push(d);while(n%d===0n)n/=d;
}if(n>1n)a.push(n);return a}
function pow(a,n,m){let b=1n;while(n){if(n&1n)b=b*a%m;a=a*a%m;n>>=1n;}return b}
for(const [k,e,p,d,r] of data){
 if(k+(1n<<e)!==p||fs(p).join()!==String(p)||((p-1n)%d)!==0n
   ||pow(2n,d,p)!==1n||fs(d).some(q=>pow(2n,d/q,p)===1n)
   ||fs(d).at(-1)!==r) throw Error(String(k));
}
for(const p of [100001n,100002n])if(fs(p).join()===String(p))throw Error("sharp generic cutoff");
if(fs(100003n).join()!=="100003")throw Error("prime cutoff");
```

The relation to a tournament or a Rule 90 picture is only a suggested next move: a marked address lifts to a full arithmetic fiber with controlled support per allowed prime. A parity scan of the fiber is not the OR certificate that must cover it. This complements the repository's [signed guard method](https://github.com/eliottcassidy2000/math/blob/688ae9b19774450a91d7990daf4bacfcd92139c7/research/sierpinski-78557-172-signed-guards.md), which forces one distinct covering prime per pairwise-disjoint integer guard rather than one per required piece of a single CRT fiber.
