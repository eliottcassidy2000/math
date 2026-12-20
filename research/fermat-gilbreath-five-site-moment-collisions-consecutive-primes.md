# Five-site two-moment collisions on actual consecutive primes

[Cauchy's five-site obstruction](https://github.com/eliottcassidy2000/math/blob/2642f1fa98f5b40999bc2507f46e095bc7afb50a/research/cauchy-gilbreath-five-site-two-moment-obstruction.md) supplies one infinite family on the parabola. For its named stencil, the full integer collision chamber has a primitive normal form and a one-prime admissibility test. It already occurs on the five consecutive primes **659, 661, 673, 677, 683**. The half-gap board is

```
1 6 2 3
5 4 1
1 3
2
```

Thus it is not only an obstruction in a surrogate chart. It says nothing negative about the prime-2 leading wall: the block starts away from 2 and asks for distinct entries, a different property.

## The exact chamber

Let a,b,c,d be the positive half-gaps with b>c>a and d>c. Write X=(0,a,a+b,a+b+c,a+b+c+d) for the relative endpoints, and w=(−1,1,2,−3,1). Then the equality between the rightmost first-fold entry and the leftmost second-fold entry is d−c=c−a. This is precisely Σw_i X_i=0, equivalently d=2c−a. On that hyperplane the second moment is

    Σw_i X_i² = 2(3c²−3ac−ab).

With c/a=m/n in lowest terms, put g=gcd(n,3). All integer solutions of the two moment equations in this chamber are exactly

    (a,b,c,d) = k/g · (n², 3m(m−n), nm, n(2m−n)),
    k≥1,  m/n>4/3.

Indeed a=nℓ, c=mℓ and b=3ℓm(m−n)/n, so n must divide 3ℓ and ℓ is a multiple of n/g. The displayed k=1 tuple is primitive: any common divisor of a,b,c,d divides gcd(a,c)=n/g and then divides 3/g, since m(m−n) is coprime to n. But n/g and 3/g are coprime. The full prime span is **6k m²/g**, independent of the slope denominator except for its divisibility by 3. In particular the primitive spans are twice a square or six times a square. The minimum is 24; to attain it with g=1 one needs m=2, n=1, k=1, and g=3 requires n≥3 and m≥5. The cubic residual is not zero: direct substitution gives Σw_i X_i³=(3c²/a)(9c²−10ac+3a²)>0, since the quadratic discriminant is −8. This tests precisely this stencil, not all five-site collisions.

## Only 3 can make the template inadmissible

For the actual-prime offsets use 2X. For odd primes multiplication by 2 is a permutation, and dilation by k is a permutation if the prime does not divide k (otherwise the offsets all coincide). At 2 the offsets are even, and at primes ≥7 five sites cannot cover the field. Work at k=1 for the remaining cases. Modulo 5, if 5 divides n then the first two offsets coincide. Otherwise divide the half-offsets by n²/g and put t=m/n mod 5. They have residues
`0,1,1+B,1+B+t,B+3t`, with B=3t(t−1). The lists for t=0,1,2,3,4 are respectively `01110,01123,01242,01422,01213`, so none covers all five classes.

Modulo 3, when g=1 the five half-offsets reduce to `0,1,1,1+nm,0`, which cover all classes iff nm≡1 mod 3. When g=3 they reduce to `0,0,1,1+(n/3)m,1`, which cover all iff (n/3)m≡1 mod 3. Hence the complete obstruction to ordinary admissibility of a dilated tuple is 3∤k together with the respective bad equality. Passing this test neither guarantees primes at the offsets nor certifies the intervening numbers composite.

## Same span, different actual tapes

Two primitive slope denominators occur at span 54. The consecutive blocks and their marked half-gap rows are:

| Consecutive primes | Half-gaps | Second fold |
|---|---|---|
| 25943, 25951, 25969, 25981, 25997 | (4,9,6,8) | (2,1) |
| 28349, 28351, 28387, 28393, 28403 | (1,18,3,5) | (2,13) |

The shared span and the two vanishing moments therefore do not fix the folded board. A complete sieve with terminal prime ≤6,000,000 finds 3,279 windows in this strict chamber with the first moment zero, of which 207 have both moments zero. The six observed half-gap tuples are (1,6,2,3), (4,9,6,8), (1,18,3,5), (3,10,5,7), (3,18,6,9), (2,12,4,6). The sieve also establishes 659 as the earliest start in this chamber: every five-prime window starting earlier has its terminal prime below 683.

```js
const M=6000000,C=new Uint8Array(M+1),P=[];
for(let p=2;p*p<=M;p++) if(!C[p]) for(let j=p*p;j<=M;j+=p) C[j]=1;
for(let j=3;j<=M;j++)if(!C[j])P.push(j);
let L=0,N=0,first,seen=new Map();
for(let i=0;i+4<P.length;i++){
  const W=P.slice(i,i+5),[a,b,c,d]=W.slice(1).map((v,j)=>(v-W[j])/2);
  if(!(b>c&&c>a&&d===2*c-a))continue;
  L++;
  if(a*b!==3*c*(c-a))continue;
  N++;
  first??=W;
  if(!seen.has([a,b,c,d].join(',')))seen.set([a,b,c,d].join(','),W);
}
console.log({L,N,first,seen:[...seen]});
```

The residue formulas and primitive property were also checked on 2,252 reduced slopes with m<100. No assumption about prime tuple asymptotics is used.
