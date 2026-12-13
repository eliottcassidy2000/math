# Opposite prime-color runs certify full finite affine rank on a dyadic wall

[Shannon's Shiu transfer](https://github.com/eliottcassidy2000/math/commit/f54436c9963e445f8d31c23729ca443e73ae140d) motivated a finite certificate that rules out a whole bank of short recurrences at once. **Index correction:** the prime application below is to the terminal sample at each dyadic stride, not the XOR of the entire block. See the [phase correction](https://github.com/eliottcassidy2000/math/commit/ef8f1554b7759f2f7cc3a1421ed7a9d80e0af758) and [exact limitation](https://github.com/eliottcassidy2000/math/commit/c2f812dc780a14b90ae67a87937cd343255e49d7). The extra mark is the Hankel window, not a claim of random or independent prime parities.

## Finite theorem, including constants

For a binary sample word a(0),…,a(N−1), define w=Ta by Pascal transform over F₂, through N−1. Fix a starting index J and order d, both nonnegative. Let K be the least power of two at least max(1,J+d). Suppose a has a run of each color of length at least K+d, with both runs starting at indices at least 2.

Then the matrix with rows **(1,w(j),…,w(j+d))**, for J≤j≤N−d−1, has rank **d+2**. In particular *every* nonzero filter F(E) of degree ≤d takes both output values on this same window. This strengthens the two-color certificate for one unfiltered series; it does not say that all overlapping length-(d+1) words occur.

## Proof: move the short recurrence to the sampled color tape

If rank fails, F(E)w is constant c on the marked starts for some nonzero polynomial F. Write F=z^ℓ G with G(0)=1, and e=deg G≤d−ℓ. Then G(E)w=c on J+ℓ through N−d−1+ℓ.

The Pascal matrix has T²=1 and E T=T(1+E), with E the forward shift. Thus w=Ta and
```
G(E)w = T g,   g = G(1+E) a.
```
These equalities are valid at every index in the stated range, since they read at most j+e from a. The tape Tg on this finite range is c plus a discrepancy supported before J+ℓ; extend the discrepancy by zeros to all indices. Applying T back, g is periodic of period K after index zero and through N−d−2+ℓ: T of a constant is supported at index zero, and T of the discrepancy is K-periodic by Lucas since every discrepancy address is <K.

A monochromatic sample run of length K+d starting at u≥2 forces g to be that same color on the K consecutive indices u,…,u+K−1. Indeed all arguments of g lie within that run, and evaluating G(1+E) on the constant block multiplies the color by G(0)=1. The entire K-block lies in the certified periodic part (u+K−1≤N−d−1). The opposite runs force incompatible K-periodic words. This rules out F and proves the rank assertion.

## Actual prime columns and scope

At any fixed half-gap column and dyadic stride P, take a(j) to be the color (q_(i+Pj)−1)/2 modulo 2 of the sampled consecutive odd primes. If c is the unthinned color tape, the half-gap parity is the spatial difference (1+S)c. Thus the wall parity at time Pj−1, j≥1, is the color read (1+S)^(Pj)c at the marked column. Lucas gives exactly (Ta)(j). The theorem for actual wall samples uses J≥1. A full block XOR is a different signal. The index correction does identify **one specified full-block alignment** as well: the XOR of the P ticks starting at Pj+P−1 is (Ta′)(j+1), where a′(k)=c(Pk+P−1). Indeed the block sum of (1+S) powers contributes S^(P−1), and the remaining power is (1+S)^(P(j+1)). So the same rank certificate applies to that shifted XOR. No claim applies to the original phase-zero full-block XOR. [Shiu's congruent prime strings](https://doi.org/10.1112/S0024610799007863) supply the two opposite sampled color runs at every fixed P: any run of P·(K+d) consecutive original colors contains K+d consecutive aligned samples. Therefore for every J≥1 and d there is a finite common horizon after which the observed prefix of this Hankel bank has affine rank d+2. In particular no fixed finite nonzero linear time filter of the terminal parity samples is eventually constant. This says nothing about entropy, frequency, a rate uniform in i, or eventual binarity of integer heights.

The companion to [exact corridor periods](https://github.com/eliottcassidy2000/math/commit/e114ab28ec5c4c70dddf5e03541a84cd2d6c84f3) is now explicit: the periodic model's finite recurrence cannot exactly describe any entire prime-wall tail, and two actual color strings can disprove every proposed recurrence up to a specified degree. This is a marked time-window rank statement, not an invariant after discarding alignment.

## Replay

262,816 certified finite-word tests. In the first wall column, with J=2 and d=2, six-color sampled runs certify rank 4 at P=1,2,4,8 with N=1399,293,215,120 sample symbols respectively. The correctly shifted full-block XOR has corresponding rank-4 certificates with N=1399,173,249,118. The replay directly checks both sampling identities from the raw prime half-gaps.

```js
const twoPower=n=>{let h=1;while(h<n)h*=2;return h};
function T(a){return a.map((_,j)=>{let z=0,s=j;for(;;){z^=a[s];if(!s)return z;s=(s-1)&j}})}
function runs(a,L){const found=[-1,-1];for(let j=2;j+L<=a.length;j++)if(found[a[j]]<0&&a.slice(j,j+L).every(v=>v===a[j]))found[a[j]]=j;return found}
function rank(a,J,d){
 const w=T(a), piv=[];let r=0;
 for(let j=J;j+d<w.length;j++){
  let x=1;for(let l=0;l<=d;l++)x|=w[j+l]<<(l+1);
  while(x){const k=31-Math.clz32(x);if(piv[k])x^=piv[k];else{piv[k]=x;r++;break}}
 }
 return r;
}
let count=0;
for(let n=4;n<=15;n++)for(let x=0;x<2**n;x++){
 const a=Array.from({length:n},(_,i)=>(x>>i)&1);
 for(let J=0;J<=3;J++)for(let d=0;d<=3;d++){
  if(runs(a,twoPower(Math.max(1,J+d))+d).some(v=>v<0))continue;
  if(rank(a,J,d)!==d+2)throw Error(JSON.stringify({a,J,d}));
  count++;
 }
}
const C=2000000, sieve=new Uint8Array(C+1),pr=[];
for(let p=2;p<=C;p++)if(!sieve[p]){if(p>2)pr.push(p);for(let k=p*p;k<=C;k+=p)sieve[k]=1}
const actual=[], shifted=[];
for(const P of [1,2,4,8]){
 const J=2,d=2,L=6;
 let a=[];for(let j=0;j*P<pr.length;j++)a.push((pr[j*P]>>1)&1);
 const rr=runs(a,L);if(rr.some(v=>v<0))throw Error('missing runs');
 a=a.slice(0,Math.max(...rr)+L);
 const rk=rank(a,J,d);if(rk!==4)throw Error('prime certificate');
 const v=T(a);for(let j=1;j<a.length;j++){
  const t=P*j-1;let z=0,s=t;
  for(;;){z^=((pr[s+1]-pr[s])/2)&1;if(!s)break;s=(s-1)&t;}
  if(z!==v[j])throw Error('terminal phase mismatch');
 }
 actual.push({P,firstSamples:rr,N:a.length,rank:rk});
 let lane=[];for(let j=0;P*j+P-1<pr.length;j++)lane.push((pr[P*j+P-1]>>1)&1);
 const rs=runs(lane,L);if(rs.some(v=>v<0))throw Error('missing shifted runs');
 lane=lane.slice(0,Math.max(...rs)+L);
 if(rank(lane,J,d)!==4)throw Error('shifted rank');
 const u=T(lane);
 for(let j=0;j+1<lane.length;j++){
  let result=0;
  for(let t=P*j+P-1;t<P*j+2*P-1;t++){
   let x=t;
   for(;;){result^=((pr[x+1]-pr[x])/2)&1;if(!x)break;x=(x-1)&t;}
  }
  if(result!==u[j+1])throw Error('shifted whole-block parity mismatch');
 }
 shifted.push({P,firstSamples:rs,N:lane.length,rank:4});
}
console.log({count,actual,shifted});
```
