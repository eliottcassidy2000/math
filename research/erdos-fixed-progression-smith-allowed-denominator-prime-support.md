# Fixed-progression neutral repairs: the prime supports and the first mixed denominators

[Lagrange's fixed-progression criterion](https://github.com/eliottcassidy2000/math/blob/0c06a8f7bfa8dc42cf59c073011317193087dc22/research/erdos-smith-neutral-repair-in-fixed-prime-progressions.md) says the original prime progressions permit a neutral Smith repair precisely when D=2^a M with M odd, a<=1, and 2^D=−1 mod M. This has an exact characterization in terms of the prime support, with a least exponent vector on each allowable support.

Let S be a finite set of odd primes. For each ell in S write
```
ord_ell(2)=2^v(ell) h(ell),    h(ell) odd.
```
Then S occurs as the support of M **iff** each v(ell)=a+1 and every prime dividing h(ell) belongs to S. When this holds the possible exponents e_p in M are exactly the independent inequalities
```
e_p >= max(1, max_(ell in S) v_p(h(ell)))    for p in S.
```
The empty support gives D=2 when a=1 (D=1 is below the stated menu range). The dependencies only go to smaller primes, because h(ell) divides ell−1. This distinguishes support closure from the exponent budget.

**Proof.** Necessity at each prime follows because the order of 2 divides 2D and not D. For sufficiency, the order modulo ell^e differs from the order modulo ell by a factor dividing ell^(e−1), as follows by reducing units and using its ell-group kernel. Consequently its odd part still divides M: the extra factor uses only ell and fits automatically, since h(ell) is coprime to ell. Its 2-valuation is exactly a+1. Hence 2^D has order two modulo every ell^e, and in that ring the only element of order two is −1. The CRT completes the proof. In particular increasing exponents on a fixed allowable support can never spoil neutrality.

## First departures from the one-prime supports

For a=0 the least prime must be 3. If ell is the first prime beyond 3, its odd order part is a power of 3. If the exponent of 3 is at most one, the only possibilities are orders 2 and 6; all their relevant prime factors divide 2³+1=9. Thus a second prime needs exponent at least two on 3. Any such prime is at least 19: among orders 18 or higher the prime is at least 19, and orders 2 or 6 already failed. The minimum odd mixed denominator is **171=3²·19**, since ord_19(2)=18.

For a=1 the least prime must be 5. The second prime ell must have order 4 times a power of 5. Order 4 gives only 5; order 20 gives a prime divisor other than 5 of 2¹⁰+1=1025=5²·41; order at least 100 forces ell>=101. Thus the minimum even mixed denominator is **410=2·5·41**, since ord_41(2)=20.

There are allowable supports of arbitrarily large cardinality in both cases. Given a nonempty allowable M, hold its support fixed and increase the exponent of its smallest prime p by multiplying M by p^j. At each old prime the valuation of 2^(D p^j)+1 grows at most linearly in j: apply the odd-exponent lifting identity at 2^D≡−1 mod ell. But the logarithm of the integer itself grows exponentially in j. It must acquire a new prime divisor q for some j. Multiplying this new admissible D p^j by q preserves the congruences at old primes (the exponent multiplier is odd), adds the congruence at q, and introduces no other support. Iterate.

This does not retune the old costs, unlike the [one-retuned-remainder construction](https://github.com/eliottcassidy2000/math/blob/bc0e80581c44a548b722a6ba7772401f6b5672e4/research/erdos-smith-repair-one-retuned-remainder-all-denominators.md), and does not claim integer realizations of the comparison LP. The [older all-but-one Smith repair](https://github.com/eliottcassidy2000/math/blob/6bb5f0c23b9fe382500d4b3a88877b67442a61b2/research/erdos-all-but-one-smith-denominator-price-neutral-repair.md) and the [Pell first-apparition removal](https://github.com/eliottcassidy2000/math/blob/a1a785d78cd40eb8cf834b3a1a6e4494f1466443/research/erdos935-pell-rank-eliminates-composite-odd-index-part.md) provide two different reasons to keep a descending named prime dependency rather than just a numerical product.

## Three-prime cutoff (finite exact replay)

With three distinct odd primes in M, the first odd denominator is 97641=3²·19·571 and the first even one is 207050=2·5²·41·101. The congruence checks only need the range up to the displayed witness in each parity.

```js
function count(n){let k=0;for(let p=3;p*p<=n;p+=2)if(n%p===0){
 k++;while(n%p===0)n/=p;
}return k+Number(n>1);}
function pow(a,n,m){let r=1;while(n){if(n%2)r=r*a%m;
 a=a*a%m;n=Math.floor(n/2);}return r;}
for(const [v,want] of [[1,97641],[2,207050]]){
 let first=0;for(let m=3;v*m<=want;m+=2)
  if(count(m)>=3&&pow(2,v*m,m)===m-1){first=v*m;break;}
 if(first!==want||count(want/v)!==3)throw Error([v,first]);
}
```
