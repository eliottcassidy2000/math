# Three evenly spaced prime eta tapes, and the least shared step

Let Q(p)=(p²−1)/24 on primes greater than 7. The [two-tape unitary factor criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/58f6490bacc5c2267a371dd7fcc4dd873cf151f0/research/gilbreath-eta-prime-only-aliases-unitary-factor-cube.md) has a three-tape refinement when the successive translations on the Q scale are **equal**. The smallest positive squared step with at least two aligned positions in all three tapes is **10,920**, or **455 on the eta scale**. The three increasing prime tapes are
```
(31,167), (109,197), (151,223).
```
Their one-gap first eta rows are all exactly **1122**. The six primes are distinct. These are prime-valued but not consecutive-prime tapes. This does not exclude four translations at *unequal* offsets.

At most three equally spaced tapes can share even one aligned position by [Fermat's no-four-squares-in-AP theorem](https://arxiv.org/abs/0712.3850). A single aligned position already occurs at squared step 840, with (23,37,47), but a single position provides no observed gap.

## Reduction to a congruent number and a finite sharp minimum

Write one aligned triple p<q<r with q²−p²=r²−q²=4M. The squares of primes greater than 7 are 1 mod 24. The nonzero square sets mod 5 and mod 7 are respectively {1,4} and {1,2,4}; neither contains a three-term nonconstant arithmetic progression. Thus **840 divides 4M**, or 210 divides M. The common difference is the area of the integer right triangle (r−p,r+p,2q); equivalently the primitive triangle with legs (r−p)/2,(r+p)/2 and hypotenuse q has area **M**. This is the integral prime-root subset of the [three-squares congruent-number correspondence](https://kconrad.math.uconn.edu/articles/congruentnumber.pdf), not a rank estimate on the elliptic curve. The primitive claim holds because a common divisor of the two legs divides both distinct primes p and r.

For a given M, the pair p,q is uniquely obtained from each candidate unitary split u v=M by p=v−u and q=v+u. Append r only if 2q²−p² is a prime square. This checks all possibilities, with no cutoff on root size. The short replay through M=2730 finds at most one successful split at each earlier positive multiple of 210 and finds exactly the two displayed at 2730:
```js
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true};
function triples(M){
 const out=[];
 for(let u=1;u*u<M;u++)if(M%u===0){
  const v=M/u,p=v-u,q=v+u,z=2*q*q-p*p,r=Math.floor(Math.sqrt(z));
  if(p>7 && r*r===z && prime(p)&&prime(q)&&prime(r))out.push([p,q,r]);
 }
 return out.sort((a,b)=>a[0]-b[0]);
}
for(let M=210;M<2730;M+=210)if(triples(M).length>1)throw Error(M);
if(JSON.stringify(triples(2730))!=='[[31,109,151],[167,197,223]]')throw Error('min');
```

## An independent primitive-triangle scan

Any such triple gives coprime positive integer legs a,b and prime hypotenuse q. Euclid's primitive pair m,n therefore enumerates all triples up to any root cap: a=m²−n², b=2mn, p=|a−b|, r=a+b and M=ab/2. No gcd check on m,n is needed when q is prime. For largest root ≤5,000,000 there are **9,676** triples, using **9,667** different M. Exactly nine M occur twice, and none occurs three times. This is only a bounded search for a common two-gap first row across three equally spaced tapes.

```js
const N=5000000,c=new Uint8Array(N+1);
c[0]=c[1]=1;
for(let i=2;i*i<=N;i++)if(!c[i])for(let j=i*i;j<=N;j+=i)c[j]=1;
const mm=new Map();
for(let m=2;m*m+1<=N;m++)for(let n=1+(m%2);n<m&&m*m+n*n<=N;n+=2){
 const q=m*m+n*n,a=m*m-n*n,b=2*m*n,p=Math.abs(a-b),r=a+b;
 if(r>N||p<=7||c[p]||c[q]||c[r])continue;
 const M=a*b/2;mm.set(M,1+(mm.get(M)||0));
}
const twice=[...mm].filter(([,k])=>k===2).map(([M])=>M).sort((a,b)=>a-b);
if(mm.size!==9667||Math.max(...mm.values())!==2||
 twice.join()!=='2730,7980,71610,106260,2042040,29099070,122000970,4577268150,5830870290')throw Error('census');
```
The two-tape cube sees only one factor split at a time. The third tape forces those splits into a primitive Pythagorean triangle of fixed area; adding a fourth equal step runs into a different, global square obstruction. No part of the argument treats the fixed prime-2 wall.
