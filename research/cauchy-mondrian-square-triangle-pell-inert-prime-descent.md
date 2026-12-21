# An inert prime in the Pell seed kills its entire odd-multiple lane

This strengthens [Littlewood's Mersenne-prime filter](https://github.com/eliottcassidy2000/math/blob/fed6dccab1f04031fbd7b953f5e52dc62fa0be23/research/littlewood-mondrian-square-triangle-pell-mersenne-filters.md) for the [square–triangle cubic period-gap question](https://github.com/eliottcassidy2000/math/blob/cbf28792cebbc7f5f61b24329985a9e6feeb5e6f/research/lagrange-mondrian-square-hexagon-sharp-cubic-pell-gap.md). A single inert prime in the seed does not merely force a larger index: **no odd multiple repairs it**. This excludes entire lanes, but not all lanes, so does not settle the sharp constant.

Let x_n+y_n sqrt(3)=(2+sqrt(3))^n. Then the set of indices at which x_n is a Gaussian norm is **closed under taking divisors with odd quotient**: if d divides n, n/d is odd, and x_d is not a Gaussian norm, then x_n is not a Gaussian norm.

## Why Gaussian norm repair cannot finish

Suppose p=3 mod 4 divides x_d to odd valuation and that x_n is a Gaussian norm with m=n/d odd. For odd m write Q_m(t)=T_m(t)/t, where T_m is the usual Chebyshev polynomial. The constant coefficient of Q_m is (−1)^((m−1)/2)*m. The identity x_n=x_d Q_m(x_d) forces p|m, for otherwise Q_m(x_d) is a unit mod p and p stays to odd valuation.

Consider the smaller intermediate index dp, which still divides n with odd quotient. The factor Q_p(x_d) is 1 mod 4. If x_d is odd this follows by evaluating T_p at x_d≡±1 mod 4. If x_d is even, all nonconstant terms of Q_p are multiples of x_d², and its constant term is −p≡1 mod 4. Also Q_p(x_d) has p-adic valuation exactly one: its constant term is −p and all other terms are 0 mod p². Therefore Q_p(x_d)/p is 3 mod 4 and has some prime q=3 mod 4 to odd valuation, with q distinct from p. Such a q cannot divide x_d: otherwise it would divide Q_p(x_d)≡−p mod q. Hence q divides x_(dp) to odd valuation and is a fresh obstruction.

Moreover q>p. The Pell identity excludes q=3 from x_(dp). In the split or nonsplit quadratic residue algebra at q, let alpha=2+sqrt(3). The conditions q|x_(dp), q∤x_d imply that alpha^(2d) has order 2p: its pth power is −1 but it is not itself −1. The order of alpha divides q−1 in the split case and q+1 in the nonsplit norm-one case. Thus p divides q−1 or q+1, and an odd prime q≠p with this property must exceed p. (In fact the argument only needs q∤x_d for freshness and dp>d for a contradiction by strict index growth.)

Now apply the argument again to (dp,q) inside the same fixed n. It forces an unending strictly increasing chain of divisors of n, impossible. This proves odd-divisor inheritance rigorously, rather than assuming that repeated repairs converge.

## Application to the open gap

At numerator 3 the square–triangle near-match requires a=x_n and b=3y_n/4, with a Gaussian norm and b an Eisenstein norm. If n=2^s*m with m odd and s>=1, the doubling identity y_(2d)=2*x_d*y_d gives v_2(y_n)=s+1: at odd d, y_d is odd and x_d has valuation one, and at even d x_d is odd. Since 2 is inert in the Eisenstein integers, v_2(b)=s−1 must be even. So s is odd. The odd-divisor inheritance now excludes every s for which x_(2^s) has an inert Gaussian factor of odd valuation, *regardless of the size or factorization of m*.

Here are exact small-prime certificates, expressed by x_(2^s)/p mod p being nonzero:
```
s    p            quotient mod p
1    7    1
3    31    18
5    127    98
11    8191    4543
15    131071    70653
17    524287    16058
19    39845887    34710552
29    2147483647    2051058071
```
In particular the n=8 lane is impossible, not merely delayed to n=150,536. The first odd valuation not excluded by these certificates is s=7. No assertion is made that it is admissible. For a Mersenne prime p=2^(s+2)−1, p divides the seed for structural reasons: 2 is a square mod p, 3 is nonsquare, and beta=(1+sqrt(3))/sqrt(2) has norm −1. Then alpha=beta² and alpha^((p+1)/2)=−1, giving the required 2-power order. The remaining valuation test is still necessary.

Exact replay by trial division for the listed primes and repeated doubling modulo p²:
```js
for(const [s,ps,rs] of [[1,"7","1"],[3,"31","18"],[5,"127","98"],[11,"8191","4543"],[15,"131071","70653"],[17,"524287","16058"],[19,"39845887","34710552"],[29,"2147483647","2051058071"]]){
 const p=BigInt(ps),P=p*p;
 if(p%4n!==3n)throw Error("not inert");
 for(let d=3n;d*d<=p;d+=2n)if(p%d===0n)throw Error("not prime");
 let x=2n;
 for(let j=0;j<s;j++)x=(2n*x*x+P-1n)%P;
 if(x!==p*BigInt(rs)||!x)throw Error("valuation");
}
```
