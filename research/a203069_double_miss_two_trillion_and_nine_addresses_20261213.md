# The A203069 unread-prime collar through two trillion

The [exact 11-prime collar criterion](https://github.com/eliottcassidy2000/math/commit/26eb331f45cae4eb1102ee963081c6698f0d29eb) tests the center p against B={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}, and requires both p−36 and p−34 to be composite (except the first pair). The [third pair certificate](https://github.com/eliottcassidy2000/math/commit/8888a8105f00db55ff9dfc477ec2808193a7d5ce) ends at center 724,266,510,287. The same certified sieve, independently executed on the new interval above that center through **2,000,000,000,000**, finds **no further B-constellation at all**, so no fourth pair with center in this interval. Precisely 21,466,462 wheel candidates are visited, and 8,562 pass through prime 997. “Unread” concerns primality-query sites; the integers themselves are still in the permutation.

## Nine addresses, with a single doubly protected address

After the small exceptional primes, the admissible residues modulo 210, 11, and 13 are respectively 47, {1,3,9}, and {8,9,12}. This gives exactly nine addresses mod 30030. The eleven offsets force the following table of small-factor protections; an empty entry asserts nothing about compositeness.

| p mod 30030 | Forced small divisor of p−36 | Forced small divisor of p−34 |
| ---: | --- | --- |
| 47 | 11 | 13 |
| 4247 | | 11 |
| 5927 | | |
| 6977 | 11 | |
| 8237 | | 13 |
| 15167 | | |
| 25037 | | 11 |
| 27347 | | 11 and 13 |
| 27767 | 11 | |

Proof: the p−36 site is divisible by 11 at r₁₁=3 and would need r₁₃=10 for 13 (impossible); p−34 is divisible by 11 at r₁₁=1 and by 13 at r₁₃=8. The primes 2,3,5,7 divide neither. The third center is in 27347, the address pinning both small primes to the *same* collar rather than one to each. Its other collar factors are supplied in the third-pair certificate. There is one doubly protected address, six singly protected, and two with neither site automatically composite on this wheel.

## Conditional leading term, without conjecturing longer tuples

Write N(B;X) for the count of B-constellations and D(X) for double-miss centers. The exact criterion gives, unconditionally,
[
 -O(1)\le N(B;X)-D(X)\le O(1)+N(B\cup\{-36\};X)+N(B\cup\{-34\};X).
]
The two augmented fixed tuples have twelve distinct shifts. By the [standard Selberg upper-bound sieve for fixed prime tuples](https://people.math.harvard.edu/~landesman/assets/analytic-number-theory-notes.pdf#page=111), each count is O(X/log¹²X), allowing an O(1) exceptional prefix at any obstructing prime. Therefore the Hardy–Littlewood asymptotic for **B alone** implies
[
 D(X)\sim \mathfrak S(B)\int_2^X\frac{dt}{(\log t)^{11}}.
]
No asymptotic or even infinitude is assumed for either twelve-tuple or the thirteen-tuple. The result does not give an unconditional infinitude and an ordinary leading-term conjecture for B does not determine a second asymptotic coefficient.

If one additionally assumes Hardy–Littlewood in each of the nine fixed progressions, each address contributes exactly one ninth of this same leading term: its linear-form singular series differs only at primes dividing 30030, and for each of those all eleven intercepts are coprime. In physical center coordinate p the nine leading coefficients are equal, and the larger-prime local root counts are independent of the address. There is no implication that the protected address hits first or captures a positive fraction unconditionally.

## Exact interval replay

This uses the earlier wheel through 29 as a complete candidate cover, then filters via exact divisibility through 997. Stop each BigInt strong probable-prime test as soon as a valid compositeness witness is found, and certify any remaining eleven-tuple by trial division. There is no reliance on a deterministic Miller–Rabin range. All ordinary integer products here are exact under the 2^53 bound. A zero count on this interval does not make a claim about any later interval.

```js
const A=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const ps=[];
for(let p=2;p<=997;p++)if(ps.every(q=>p%q))ps.push(p);
const mask=p=>{
  const t=new Uint8Array(p).fill(1);
  for(const h of A)t[((-h%p)+p)%p]=0;
  return t;
};
let R=[47], M=210;
for(const p of [11,13,17,19,23,29]){
  const t=mask(p), S=[];
  for(let j=0;j<p;j++)for(const r of R)
    if(t[(r+j*M)%p])S.push(r+j*M);
  R=S; M*=p;
}
const T=ps.filter(p=>p>29).map(p=>[p,mask(p)]);
function compositeWitness(n,a){
  let e=n-1n,s=0,x=1n;
  while(e%2n===0n){e/=2n;s++;}
  while(e){if(e%2n)x=x*a%n;a=a*a%n;e/=2n;}
  if(x===1n||x===n-1n)return false;
  for(let j=1;j<s;j++){x=x*x%n;if(x===n-1n)return false;}
  return true;
}
const prime=n=>[2n,3n,5n,7n,11n,13n,17n]
  .every(a=>!compositeWitness(BigInt(n),a));
function trial(n){
  if(n<2)return false;
  for(let d=2;d*d<=n;d++)if(n%d===0)return false;
  return true;
}
const hi=2_000_000_000_000, prefix=[], points=[];
for(let p=47;p<=1027;p+=210)if(A.every(b=>trial(p+b)))prefix.push(p);
let visits=0,survive=0;
for(let base=Math.floor(724266510287/M)*M;base<=hi;base+=M)for(const r of R){
  const p=base+r;
  if(p<=724266510287||p>hi)continue;
  visits++;
  let good=true;
  for(const [q,t] of T)if(!t[p%q]){good=false;break;}
  if(!good)continue;
  survive++;
  if(A.every(b=>prime(p+b)) && A.every(b=>trial(p+b)))points.push([p,trial(p-36),trial(p-34)]);
}
if(visits!==21466462||survive!==8562||points.length)throw Error("wrong interval certificate");
console.log({visits,survive,points});
```

## Addendum: fourth pair independently confirmed; fifth center exceeds six trillion

The [collaborators' fourth-pair certificate](https://github.com/eliottcassidy2000/math/commit/543ab9c57ea63aa0c87669cf22af9dc825bf72e5) gives center 2,722,857,425,027. I repeated the scan from two trillion through that center: 12,163,353 candidates after the 29-wheel, 4,977 through 997, and precisely two cores. At 2,356,607,730,797 the left collar is prime and the right composite; at 2,722,857,425,027 both are composite. This independently matches the reported fourth pair.

Continuing from immediately after the fourth center to **6,000,000,000,000**, I found **no 11-prime core**. In this second extension, 55,143,708 wheel candidates are visited and 22,350 pass through prime 997. In particular, the fifth pair, if it exists, has center above six trillion. This does not guess the fifth pair.

To reproduce the two extension runs, replace the lower endpoint literal 724266510287 (in both the base initialization and the interval filter) and the upper endpoint hi with these values, respectively:

| Open lower endpoint | Closed upper endpoint | visits | survive | points, with prime-collar flags |
| ---: | ---: | ---: | ---: | --- |
| 2000000000000 | 2722857425027 | 12163353 | 4977 | [2356607730797,true,false], [2722857425027,false,false] |
| 2722857425027 | 6000000000000 | 55143708 | 22350 | [] |

Use the corresponding final assertions or log the counters. The endpoints specify centers: the eleven primes tested can lie as far as twelve beyond the upper endpoint.
