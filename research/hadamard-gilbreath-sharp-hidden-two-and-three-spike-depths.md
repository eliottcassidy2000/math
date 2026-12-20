# Sharp two- and three-source hiding depths in cap-ten Gilbreath words

[The cap-ten length fence](https://github.com/eliottcassidy2000/math/blob/070b74a9b88a2d5bc195c3593514204e924add2a/research/shannon-gilbreath-exact-cap-ten-run-74-and-spike-density.md) limits each bounded arm to 74 gaps. [Erdős's two-source example](https://github.com/eliottcassidy2000/math/blob/9f42c957ff08d350f80e8a31c5667562ae3b7a1c/research/erdos-gilbreath-two-hidden-spikes-unbounded-depth-201.md) shows that two individually invisible spikes can interact. The last possible depth for that phenomenon is **221**. A genuinely three-way interaction reaches the full length fence at depth **298**: with the same fixed direction and any proper subset of the three spikes active, the apex stays bounded, but with all three active it grows as 2H plus a constant.

## Why the maxima are sharp

The k+1 capped arms each have length ≤74, so the depth is ≤75k+73. For k=2 this is 223. At depth 223 there is only the arm profile (74,74,74); both spike offsets 74 and 149 are submasks of 223, so both are individually visible. At 222 the three profiles come from shortening one arm by one. At least one spike is visible in each: the offsets are (73,148), (74,148), or (74,149). Thus two hidden sources cannot reach either of the last two rows. At 221 choose arms (74,72,74), offsets 74,147, and positive direction (21,17). Neither offset is a submask of 221, yet the exact apex is 2H−1,654,434 for H≥3,595,961.

For k=3 take all four arms of length 74, with offsets 74,149,224, at depth 298. In direction (167,78,73) every proper-subset slope is zero. The full slope is 2, and the exact apex with all three active is 2H−1,039,919,885,715,139 for H≥519,959,942,857,570. This is a third-order interaction at one fixed marked direction, not a claim that all two-spike directions vanish in that same cone.

## Admissibility and exact calculation

Make every arm a prefix of Shannon's first extremal cap-ten word W. Arrange that successive starts of the bounded arms have spacings x_i H, with x_i the listed direction and H a sufficiently large multiple of the product of odd primes up to the number of marked sites. Thus each joining half-gap is x_i H minus the sum of the preceding arm. At each tested prime the entire offset union is contained in the admissible residue set of W. Larger primes cannot be exhausted; 2 is automatic in ordinary units. To test a proper subset with the same wheel, replace inactive spacings by one fixed sufficiently large multiple of the wheel product. This does not affect the slopes, which are independent of constant terms.

For each cell carry (s,b) for sH+b. Subtract the pairs of its parents and choose sign lexicographically. The final slope uses exactly the same update on the slope array starting from the listed spike weights and zeros elsewhere; the choice of sign at a slope tie cannot affect any slope. This proves the bounded proper-subset claims independently of how the inactive finite spacings are chosen. The finite replay also returns a sufficient threshold for all nonzero slopes to have their specified signs. No assertion here realizes the splices on actual consecutive primes.

```js
const W=[..."32432123454234512435343533421215151354323342454321245334353454515121231321"].map(Number);
function run(sizes,X){
 let a=[];for(let i=0;i<sizes.length;i++){const D=W.slice(0,sizes[i]);for(const g of D)a.push([0,BigInt(g)]);if(i<X.length)a.push([X[i],-BigInt(D.reduce((r,g)=>r+g,0))]);}
 let H=0n;while(a.length>1)a=a.slice(1).map(([s,b],i)=>{const [t,c]=a[i],u=s-t,v=b-c;if(u){const h=(v<0n?-v:v)/BigInt(Math.abs(u));if(h>H)H=h;}return u<0||u===0&&v<0n?[-u,-v]:[u,v];});
 return [a[0][0],String(a[0][1]),String(H+1n)];
}
if(String(run([74,72,74],[21,17]))!=="2,-1654434,3595961")throw Error("two");
const x=[167,78,73];
for(let m=0;m<7;m++)if(run([74,74,74,74],x.map((v,i)=>m>>i&1?v:0))[0])throw Error(m);
if(String(run([74,74,74,74],x))!=="2,-1039919885715139,519959942857570")throw Error("three");
function prime(p){for(let t=2;t*t<=p;t++)if(p%t===0)return false;return p>1;}
let S=[0];for(const g of W)S.push(S.at(-1)+g);
for(let p=3;p<=300;p+=2)if(prime(p)&&new Set(S.map(x=>x%p)).size===p)throw Error(p);
```
