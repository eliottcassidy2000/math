# A consecutive prime triple is the maximal integral preimage of its two eta gaps

Let 3<a<b<c<2^64 be consecutive primes and observe the two first-row eta gaps `(b²−a²)/24,(c²−b²)/24`. There is **no** increasing triple of positive integers x<y<z with x>a and the same observations. The competing triple need not contain primes and has **no upper height restriction**. In fact the source is the unique integral preimage with largest first coordinate. Thus one can reconstruct by maximizing the first coordinate over the integral preimages, without prime or consecutivity tests in the decoder. Compare the [earlier two-sided consecutive-prime inverse](https://github.com/eliottcassidy2000/math/blob/45afe08d91dfa0f8df66d90b740842a032f0b7b5/research/gilbreath-eta-two-gap-unmarked-prime-reconstruction-through-64-bit.md) and [prime-tape factor cube](https://github.com/eliottcassidy2000/abstract-structures/blob/58f6490bacc5c2267a371dd7fcc4dd873cf151f0/research/gilbreath-eta-prime-only-aliases-unitary-factor-cube.md).

## Why the larger rival needs no gap or primality assumption

The aligned squares of any rival differ by one constant. If x>a then y>b and z>c. At fixed square difference A, the ordinary gap is A divided by the sum of its endpoints, so **both** rival gaps are strictly smaller. And all three rival coordinates share a parity, as the two source square differences are multiples of 4. Thus the two rival gaps are even, even if the coordinates are even. The earlier gap-ratio separation proof applies to these even gaps unchanged. Use a common G supplied solely by the source consecutive gaps. If the gap ratios agree the two triples coincide by the explicit inverse in the earlier note. Otherwise its estimate forces a≤G³/4, and all subsequent refinements of G use only the consecutive source.

The [published maximal-gap data](https://primegap-list-project.github.io/fully-analyzed/) and [record table](https://primerecords.dk/primegaps/maximal.htm) used in the earlier note give G=1550 under 2^64, so a≤930,968,750. Its next two primes still lie below 10^9. There G=282 gives a≤5,606,442. The exact small sieve then lowers the cap to 159,014. This bounds the source, not the rival.

## Exact final search and maximal-root decoder

Set A=b²−a² and B=c²−b². Try each positive even integer u<b−a dividing A, set x=(A/u−u)/2 and y=x+u, then test whether y²+B has an integral square root. The strict inequality on u is equivalent to x>a. Across 14,597 source triples there are 64,909 even-gap trials and 51,116 divisor trials. **None** yields an integral rival, before testing any primes.

For decoding without knowing a, try positive even divisors u of A with u²<A, taking the smallest u with x integral and y²+B a square; x strictly decreases with u. The genuine source qualifies, and the proof excludes any smaller u. Given the full first transformed row, that recovered first triple anchors the entire row.

The direction is sharp: the consecutive triple (17,19,23) and the smaller prime-valued triple (7,11,17) both give eta gaps (3,7), since the corresponding square differences are 72 and 168. The smaller triple skips primes. This is a first-row result only and does not reach the fixed prime-2 wall.

```js

const initial=5606442, N=initial+2000, mark=new Uint8Array(N+1), P=[];
for(let n=2;n<=N;n++) if(!mark[n]){
 if(n>3) P.push(n);
 if(n*n<=N) for(let j=n*n;j<=N;j+=n) mark[j]=1;
}
let cap=initial;const trace=[];
for(;;){
 let G=0;
 for(let i=0;i+2<P.length&&P[i]<=cap;i++)
   G=Math.max(G,P[i+1]-P[i],P[i+2]-P[i+1]);
 const next=Math.min(cap,Math.floor(G**3/4));trace.push([cap,G,next]);
 if(next===cap)break;
 cap=next;
}
if(cap!==159014)throw Error("bootstrap");
let triples=0, evenTrials=0, divisors=0, integral=0, matches=[];
for(let i=0;i+2<P.length&&P[i]<=cap;i++){
 const [a,b,c]=P.slice(i,i+3),g=b-a,A=g*(a+b),B=(c-b)*(c+b);
 triples++;
 for(let u=2;u<g;u+=2){
  evenTrials++;if(A%u)continue;
  divisors++;const x=(A/u-u)/2;if(!Number.isInteger(x))continue;
  integral++;
  const y=x+u,D=y*y+B;
  if(!Number.isSafeInteger(D))throw Error("precision");
  const z=Math.floor(Math.sqrt(D));
  if(z*z===D)matches.push([a,b,c,x,y,z]);
 }
}
if(triples!==14597||evenTrials!==64909||divisors!==51116||matches.length)throw Error("enumeration");
console.log({trace,triples,evenTrials,divisors,integral,matches});

```
