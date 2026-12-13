# A203069: third consecutive unread-prime pair

The first three pairs, in increasing order, are

| Center p | Consecutive unread primes p+6, p+12 |
|---:|---:|
| 47 | 53, 59 |
| 1,116,452,657 | 1,116,452,663, 1,116,452,669 |
| 724,266,510,287 | **724,266,510,293, 724,266,510,299** |

“Unread” means that primality at these two sites is never queried by the greedy algorithm; the integers are not omitted from the permutation.

## Why the search is exhaustive

Use [the exact collar criterion](https://github.com/eliottcassidy2000/math/commit/26eb331f45cae4eb1102ee963081c6698f0d29eb), built from Gauss's constellation and Erdős's suffix certificate. Apart from the prefix pair, the necessary and sufficient conditions are p ≡ 47 (mod 210), all eleven p+B prime for B = {−30, −28, −24, −18, −16, −10, −6, −4, 0, 6, 12}, and both p−36 and p−34 composite.

Below, centers through 1,027 are checked directly. For larger centers, the sieve primes are smaller than every p+b, so none of their divisibility tests can remove a prime. CRT extension preserves every eligible center: when a new coprime prime q is introduced, the q lifts r+jM exhaust the residues above each old residue r modulo M. Extending through 29 gives 108,864 classes modulo 6,469,693,230. Of 12,187,045 candidates above 1,027 through the new center, 4,900 survive through prime 997. Strong probable-prime tests are used **only as compositeness filters**, and trial division certifies every remaining tuple, so the proof is independent of any deterministic Miller–Rabin range bound. All Number integers are below 2^53; modular exponentiation uses BigInt. The final center has collar factorizations
- p−36 = 568,619 × 1,273,729;
- p−34 = 11 × 65,842,410,023.

## An admissible progression with both collars forced

Set p=30030t+47. The two collar sites are multiples of 11 and 13, respectively, and composite for t≥1. Every p+b avoids those primes and the other wheel primes (2, 3, 5, 7). For any prime q>13, 30030 is invertible modulo q and the eleven forms forbid at most eleven t-residues. Thus the eleven linear forms constitute one admissible prime-tuple family. The prime-tuples conjecture for **this one family** implies infinitely many double misses. This is conditional, and the progression does not capture all double misses: the third center is 27,347 modulo 30,030.

## Replay

Run the following JavaScript with Node.js.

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
const hi=724266510287, prefix=[], points=[];
for(let p=47;p<=1027;p+=210)if(A.every(b=>trial(p+b)))prefix.push(p);
let visits=0,survive=0;
for(let base=0;base<=hi;base+=M)for(const r of R){
  const p=base+r;
  if(p<=1027||p>hi)continue;
  visits++;
  let good=true;
  for(const [q,t] of T)if(!t[p%q]){good=false;break;}
  if(!good)continue;
  survive++;
  if(A.every(b=>prime(p+b)) && A.every(b=>trial(p+b)))points.push(p);
}
if(R.length!==108864||M!==6469693230||visits!==12187045||survive!==4900||
   prefix.join()!=="47"||points.join()!=="1116452657,724266510287")
  throw Error("unexpected wheel result");
if(!A.every(b=>trial(hi+b))||hi-36!==568619*1273729||
   hi-34!==11*65842410023)throw Error("invalid third-pair collar");
if(points.some(p=>trial(p-36)||trial(p-34)))throw Error("collar prime");
console.log({prefix,points,thirdPair:[hi+6,hi+12]});

const wrap=(x,q)=>(x%q+q)%q;
if(![2,3,5,7,11,13].every(q=>A.every(b=>wrap(47+b,q)!==0)))throw Error("CRT admissibility");
if((47-36)%11||(47-34)%13||hi%30030!==27347)throw Error("CRT collars");
console.log({wheel:M,residueCount:R.length,visits,survive,thirdCenterResidue:hi%30030});
```
