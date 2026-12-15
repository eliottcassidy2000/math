# From cap three to cap five: a prime-modulus decoder for odd caps

**Theorem.** Let K≥3 be odd and suppose 2K+1 is prime. In a positive-depth cone on consecutive prime half-gaps whose prime labels exceed 3, the untrimmed centered screen and the ordered raw half-gaps modulo 2K+1 determine the actual apex whenever that screen certifies cap K. In particular the least uniform modulus for cap five is **11**. This transfers the [cap-three dyadic two-spike lemma](https://github.com/eliottcassidy2000/math/blob/ccbe95c1d5fb64f1e1141318cf90d31890dc089c/research/gilbreath_mod7_all_depth_two_spike_dyadic_rigidity.md). This is not a way to certify the cap itself.

## Proof

Let m=2K+1. A singleton screen already determines the apex. For a nonsingleton screen with raw gcd G, its step is 2G, hence G≤K/2 and G is invertible mod m. After subtracting the first half-gap and dividing by G, the residue tape is known up to translation and the normalized raw span is at most floor(K/G)+1. This span bound follows because there is a screened height no larger than floor(K/G), and the next permitted height is two units larger. If G≥2, the span is at most (K+1)/2. A circular cut in the normalized residue tape requires a gap of length at least m minus that span. Two such gaps cannot fit around the circle. Hence the normalized raw shape is unique up to translation, and translating and restoring scale give the same apex.

For G=1 the raw span is at most K+1. Two different circular cuts must have gaps of length at least K. With only two occupied residues their linear separation in either lift is at least K, violating G=1. With at least three residues, the circle of length 2K+1 can have two such gaps only if the three gaps are K,K,1. Thus the only ambiguity, up to renaming and translation, is the matched alphabet
```
letter:  A     B     C
lift 1:  0     1     K+1
lift 2:  K     K+1   0 .
```
Both spans equal K+1. Since K is odd and the true screen has cap K, the common screen must be the odd progression {1,3,…,K}: an even mask would contain K+1. Both heights are therefore odd.

Primality of m forces K congruent to 0 or 2 modulo 3. If K≡0, the two mod-3 step alphabets, after translation, distinguish A and B respectively from their complementary letters; if K≡2 they distinguish B and A respectively. Avoiding the mod-3 prime residue forces each distinguished letter either to occur just once or to alternate with its complement. The reason is the same two-state walk as for cap three: with a zero step and a fixed nonzero direction there is at most one nonzero step, while opposite steps must alternate. Both distinguished letters cannot alternate, since that leaves no C. If A alternates with B,C and B is the singleton, use lift 2: the alternating A,C background has adjacent difference K, and the B edit gives difference 1 on the affected edges. Both are odd, so the second fold is all even and the apex cannot be odd. If B alternates and A is the singleton, use lift 1 for the same reason. With A and B both singletons, subtracting or reflecting about the C background yields consecutive spikes (K+1,K) and (K,K+1) in the same slots. The odd apex of each lift marks the odd Pascal coefficient of its height-K spike. Thus both source coefficients are odd in both lifts; the cited dyadic lemma gives apex 1.

## Sharp cap five on consecutive primes

The smaller moduli through 6 already fail by the [cap-three prime examples](https://github.com/eliottcassidy2000/math/blob/303441d12d7b262968d3558915418fe7b6f1a494/research/nemenyi_gilbreath_cap_three_residue_threshold_mod8_mod7_20261215.md). Here are the remaining failures, using consecutive-prime windows with matching slotwise residues and the indicated **untrimmed** centered screen:

| Modulus | Prime window starts | Raw half-gap rows | Shared screen | Actual heights |
| ---: | --- | --- | --- | --- |
| 7 | 311, 52903 | (1,2,7,3), (8,9,7,3) | {1,3,5} | 3,1 |
| 8 | 523, 569 | (9,3,5), (1,3,5) | {0,4} | 4,0 |
| 9 | 54139, 218737 | (6,6,2,7,6), (6,6,11,7,6) | {0,2,4} | 0,2 |
| 10 | 2617, 48413 | (2,6,7), (12,6,7) | {1,3,5} | 3,5 |

The first and last primes for each row are recoverable by cumulatively adding twice its gaps. The replay sieves all primes below 20 million and checks that these offsets are consecutive. No empirical absence of a mod-11 counterexample is needed for the theorem.

**An exact conditional lower neighbor at general K.** The raw triples (2,K+1,K+2) and (2+2K,K+1,K+2) coincide mod 2K, have screen {1,3,…,K}, and give K−2 and K. For K≡0 or 2 modulo 3 both four-label offset patterns are admissible: modulo 3 neither of the two cumulative half-gap walks covers all residues, physical offsets are even, and primes ≥5 exceed the number of labels. By the [composite-hole CRT and Dickson construction](https://github.com/eliottcassidy2000/math/blob/e7a6c114ec72b88e8ef8c21beca47aff4582dc61/research/gilbreath_zero_middle_unbounded_tags_one_bit_apex_union.md), both four-label patterns occur consecutively if Dickson holds. This is an obstruction at the single modulus 2K; no monotonicity in arbitrary moduli is asserted.

## Replay
```js
function scan(N=20000000,T=16){
const s=new Uint8Array(N),p=[];for(let i=2;i*i<N;i++)if(!s[i])for(let j=i*i;j<N;j+=i)s[j]=1;
for(let i=5;i<N;i+=2)if(!s[i])p.push(i);
const z=p.slice(1).map((x,i)=>(x-p[i])/2), maps=Array.from({length:12},()=>new Map()),ans={};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(let i=0;i<z.length;i++){
 let lo=z[i],hi=lo,g=0;
 for(let t=1;t<=T&&i+t<z.length;t++){
  const a=z[i+t];lo=Math.min(lo,a);hi=Math.max(hi,a);g=gcd(g,a-z[i]);
  if(hi-lo>7)break;
  if(!g||g>2)continue;
  const w=z.slice(i,i+t+1);let b=0;for(let j=0;j<=t;j++)if((j&t)===j)b^=w[j];
  const l=(b&(g&-g))?g:0,max=l+2*g*Math.floor((hi-lo-l)/(2*g));
  if(max>5||max<=l)continue;
  let v=w.slice();while(v.length>1)v=v.slice(1).map((x,j)=>Math.abs(x-v[j]));
  for(let m=7;m<=11;m++){
   const k=[g,l,max,w.map(a=>a%m).join(",")].join(":"),o=maps[m].get(k);
   if(o&&o.y!==v[0]){
    if(!ans[m]||t<ans[m].t)ans[m]={t,g,l,max,a:o,b:{p:p.slice(i,i+t+2),w,y:v[0]}};
   }else if(!o)maps[m].set(k,{p:p.slice(i,i+t+2),w,y:v[0]});
  }
 }
}
return ans;}
console.log(JSON.stringify(scan(),null,2));
```
