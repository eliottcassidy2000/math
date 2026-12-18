# The five-control Gilbreath density clocks compared on a signed spacing

This pairs the two orders in the
[overlap density clock](https://github.com/eliottcassidy2000/math/blob/4e6a6fdabb65fe6e5301ab517e4e1988da4af049/research/gilbreath-overlap-density-period-and-capped-simplex-profile.md)
rather than comparing their separate maxima or their separate
spectra. It uses the [local residue-simplex count](https://github.com/eliottcassidy2000/math/blob/1630951b1f882420a7f00ab95f660a270a702234/research/gilbreath-hard-overlap-exact-multiplicity-by-residue-simplex.md).
The objects are necessary wheel patterns, not actual prime counts.

Let delta denote the **signed** start of B minus the start of A,
in half-gap units. For A first the spacing magnitude is d=delta,
while for B first it is d=-delta. Compare the two eventual
leading coefficients on the *same residue of delta*, by
evaluating L_A(p,delta) and L_B(p,-delta). This compares two
asymptotic rays in the same signed residue, not two orders at
one physical spacing. Using the same *positive magnitude*
instead would give disjoint supports already at p=3.

## Exact result

Work modulo M=111,546,435, the product of the eight wheels.

- The A-first support has **772,616** classes. Every one is in
  the B-first support, which has **965,770** classes. The whole
  inclusion comes from a strict inclusion at prime 11; every
  other prime gives identical support.
- On the classes where both are positive, A first has the larger
  leading coefficient in **286,801**, B first in **469,015**,
  and they tie in **16,800**. There are **16,200** distinct
  positive ratios. Thus B first is more often denser, not
  uniformly denser.
- Both orders achieve their individual maximum in precisely
  **60** shared signed classes, with least positive representative
  **218,788**. At a positive signed spacing in that class use
  A first, and at a negative signed spacing in that class use
  B first. The common leading coefficient is the one in the
  earlier density calculation, 7483904/8542188963.

| p | A positive | B positive (reflected) | Both positive | Both individually maximal |
|---:|---:|---:|---:|---:|
| 3 | 1 | 1 | 1 | 1 |
| 5 | 1 | 1 | 1 | 1 |
| 7 | 1 | 1 | 1 | 1 |
| 11 | 8 | 10 | 8 | 1 |
| 13 | 13 | 13 | 13 | 1 |
| 17 | 17 | 17 | 17 | 1 |
| 19 | 19 | 19 | 19 | 3 |
| 23 | 23 | 23 | 23 | 20 |

## Proof and replay

For each p and spacing class build the forced site set from the two
old blocks and the forced suffix of the second. A remaining hole
h can stay empty only if each internal checkpoint avoids h and h-E,
where E is the relative translation between the two copies of the
free checkpoints. Count the union of these events over the holes
by inclusion-exclusion: an indicated set of holes vetoes a set V
of residues and leaves (p-|V|)^4 choices, since there are four
internal checkpoints. This is exactly the earlier local formula,
with the two orderings evaluated at opposite arguments.

CRT makes the support and simultaneous-maximizer counts products
of the entries of the table. On the joint support the coefficient
ratio is a product of five nontrivial local ratios; the common
denominator from the volume of the four-dimensional simplex cancels.
Reduce each rational product immediately and accumulate its
multiplicity. The result uses only exact integer arithmetic and
never visits all M individual spacings.

~~~js
const A=[0,1,3,4,6,9,10], B=[0,3,5,6,8,11,12];
const primes=[3,5,7,11,13,17,19,23];
const mod=(x,p)=>(x%p+p)%p;
function local(T,U,d,p){
 const E=d+U[6]-T[6];
 const forced=new Set([...T,...U.map(x=>d+x),...U.slice(0,2).map(x=>d+E+x)].map(x=>mod(x,p)));
 const holes=Array.from({length:p},(_,i)=>i).filter(i=>!forced.has(i));
 let ans=0;
 for(let mask=1;mask<2**holes.length;mask++){
  const veto=new Set();let n=0;
  holes.forEach((x,i)=>{if(mask>>i&1){n++;veto.add(x);veto.add(mod(x-E,p));}});
  ans+=(n%2?1:-1)*(p-veto.size)**4;
 }
 return ans;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let Q=new Map([["1/1",[1n,1n,1n]]]),rows=[],co=[0],M=1;
for(const p of primes){
 const a=Array.from({length:p},(_,d)=>local(A,B,d,p));
 const b=Array.from({length:p},(_,d)=>local(B,A,mod(-d,p),p));
 const both=a.flatMap((x,i)=>x&&b[i]?[i]:[]);
 const max=a.flatMap((x,i)=>x===Math.max(...a)&&b[i]===Math.max(...b)?[i]:[]);
 rows.push([p,a.filter(Boolean).length,b.filter(Boolean).length,both.length,max.length]);
 const next=new Map();
 for(const [u,v,n] of Q.values())for(const i of both){
  const c=u*BigInt(a[i]),d=v*BigInt(b[i]),g=gcd(c,d),z=c/g,w=d/g,key=z+"/"+w;
  next.set(key,[z,w,n+(next.get(key)?.[2]??0n)]);
 }
 Q=next;
 co=co.flatMap(d=>max.map(i=>{let e=d;while(e%p!==i)e+=M;return e;}));M*=p;
}
let aw=0n,bw=0n,tie=0n;
for(const [u,v,n] of Q.values()){if(u>v)aw+=n;else if(v>u)bw+=n;else tie+=n;}
const result=[M,Q.size,aw,bw,tie,co.length,Math.min(...co)].join();
if(result!=="111546435,16200,286801,469015,16800,60,218788")throw Error(result);
console.log(rows,result);
~~~

This result separates what changes when the two windows are exchanged
from what is unchanged on an aligned wheel clock. It does not
turn either density into a literal consecutive-prime count.
