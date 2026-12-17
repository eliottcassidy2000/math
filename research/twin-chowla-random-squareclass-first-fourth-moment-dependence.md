# The random multiplicative Chowla bank is three-wise independent, not four-wise

Let f be completely multiplicative with independent uniform signs on the primes. At an odd start n put Y_n=f(n)f(n+2). In any one octave (X,2X], the Y_n are *exactly unbiased and three-wise independent*, even after restricting to a named root of n(n+2) modulo an odd modulus. Four-wise independence fails in an actual named root: n=187,253,343,361 in n=1 modulo 3. This is about the random multiplicative model, not a distribution theorem for fixed Liouville signs.

## Exact distinction

For each finite set I, the expectation of the product of Y_n over I is 1 if the product of P(n)=n(n+2) is a square, and 0 otherwise, by primewise independence. For every odd n, P(n)=3 mod 4. Consequently no odd number of distinct starts can produce a square. For two starts, equality of squareclasses would mean two solutions x=n+1 to x²-dy²=1 with the same squarefree d=3 mod 4. The separation argument of the [Ferrers–Pell benchmark](https://github.com/eliottcassidy2000/abstract-structures/blob/91cd60e9e4880ab890e471ec6a12776ca5c38134/abstract-concepts/pell-squareclass-separation-and-random-named-root-chowla.md) gives an x-ratio of at least 13. In brief, the fundamental unit must have even integer part u whenever an even x occurs; successive even x skip at least one power. Multiplication by the square of that unit gives x'/x ≥ (2u²−1)+2u sqrt(u²−1) sqrt(1−1/x²) ≥ 13, because u,x≥2. Two starts in an octave cannot do that. Vanishing of all nonempty subset moments up to order three is three-wise independence for signs.

For four distinct starts, no such obstruction exists. Two exact examples are
```
P(63) P(81) P(83) P(117)   = 52002405²;
P(187)P(253)P(343)P(361)   = 5946283035².
```
The first lies in (62,124]; the second lies in (186,372] and all four starts lie in the same root class 1 modulo 3. Each of these four-sign laws is uniform on the eight even-parity words, not uniform on sixteen words: the relation is certain and every triple is uniform.

For any finite set of N starts in one octave, including any specified root mask, the fourth moment of their sum is exactly
```
3N² − 2N + 24 Q
```
where Q counts four-element subsets with square product of P(n). The first two terms account for the all-equal and two-pair contributions; all other repeated-index terms vanish by pairwise independence. For real weights w_n, replace the baseline by 3(sum w_n²)²−2 sum w_n⁴, and replace Q by the sum of products of the four weights. Thus the random prime-sign model gives an exact independent-sign *second* moment, but not the independent-sign fourth moment used by a naive higher-moment argument. The named-root witness shows that marking one root does not repair the failure.

## Exhaustive finite check

Here “first” means least largest odd start among witnesses admitting a common octave. Four starts admit a common octave exactly when their largest is less than twice their smallest (equality is impossible for odd starts). The replay finds the first unrestricted at 117 and the first in any common nontrivial odd root at 361. It is a finite minimum certification because the search starts at 1 and stops at 361. For the latter test, the largest common modulus is the gcd of the three start differences and P(n_min). No floating square roots or probabilistic hashes are needed.

```js
const N=361, primeBit=new Map(), sf=[0n,0n];
for(let n=2;n<=N+2;n++){
  let p=2;while(p*p<=n&&n%p)p++;
  if(p*p>n)p=n;
  if(!primeBit.has(p))primeBit.set(p,1n<<BigInt(primeBit.size));
  sf[n]=sf[n/p]^primeBit.get(p);
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const pairs=new Map();let first=null, firstRoot=null;
for(let b=1;b<=N;b+=2)for(let a=1;a<b;a+=2){
  if(2*a<b)continue;
  const key=sf[a]^sf[a+2]^sf[b]^sf[b+2], bank=pairs.get(key)??[];
  for(const [c,d] of bank){
    const v=[a,b,c,d].sort((x,y)=>x-y);
    if(new Set(v).size<4||2*v[0]<b)continue;
    const [n,m,k,l]=v;
    const q=gcd(gcd(gcd(m-n,k-n),l-n),n*(n+2));
    if(!first)first={v,q};
    if(q>2&&!firstRoot)firstRoot={v,q};
  }
  bank.push([a,b]);pairs.set(key,bank);
}
if(JSON.stringify(first)!=='{"v":[63,81,83,117],"q":1}' ||
   JSON.stringify(firstRoot)!=='{"v":[187,253,343,361],"q":3}')
   throw Error("four-sign dependence census");
```
