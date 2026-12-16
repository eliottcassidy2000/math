# Strip off a forced primorial before optimizing the AFA seam

In the [three-block alternating/full/alternating seam](https://github.com/eliottcassidy2000/math/blob/85d270ea440e2d8d7468e5613494acd68673e83d/research/gilbreath-alternating-full-alternating-third-wheel.md), let the block width be b=2k and write
```
A=(C+K,C)^k,    F=(C+5K)^b,    E=C+5K.
```
Here C,K>0, 3K>C (so depth b is the first hit above C+K), and 3 does not divide the filler C. Let M be the product of all primes ≤b+1 except 3. **Every admissible pair has M dividing both C and K.** This is stronger than merely forcing M into the maximum gap E. Strip that factor and the ratio search is over small integers.

The sharp reduced maximum gaps E/M at widths 8,16,32,64,128,256 are respectively **39,39,36,96,1053,1869**. At width 16 the two distinct optimal ratios are C:K=14:5 and 4:7; all five other listed minima have one optimal ratio. These are exact finite optima of the AFA family with a unit ternary filler, not optima over unrestricted tapes.

## Forced prime factors

Fix a prime p≤b+1. If E is a unit mod p, the b+1 boundary addresses of F visit all classes. Thus p divides E. The A blocks then concatenate modulo p at their even-pair addresses, since F has total increment zero. The increment per pair is D=2C+K=2E−9K, so these even addresses form one progression of b+1 points. If p≠3 and K were a unit, D would be a unit and that progression would fill the wheel. Thus p divides K and then C, including at p=2. The ternary wheel is different: E≡0 and K≠0 suffice, since C≡K≠0 implies alternating steps C+K≡−C and C, and the full block stays in place. Conversely E≡0 is necessary by the full progression. Therefore after dividing by M, the exact reduced conditions are:
```
E≡0 mod 3, K≠0 mod 3, E/8 < K < E/5,
and no wheel fills for b+1 < p ≤ 3b+1.
```
The inequalities are just 0<C<3K; the omitted high primes are automatic by cardinality. At each tested prime M is a unit, so dividing by it loses no residue information. This is the same compressed-state principle as the [atlas two/three-cut comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/c8562de89788b34f2a4708e55397170228f3bde2/concepts/guarded-computation/singleton-clock-homometric-two-cut-decks.md): the larger comparison keeps new information, but here a whole bank of small wheels can be replaced exactly by one common factor.

## Exact replay
```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const out=[];
for(const b of [8,16,32,64,128,256]){
 const P=[];
 for(let p=b+2;p<=3*b+1;p++)if(prime(p))P.push(p);
 const L=[];
 for(let E=3;E<=1869&&!L.length;E+=3){
   for(let K=Math.floor(E/8)+1;5*K<E;K++){
     if(K%3===0)continue;
     const C=E-5*K;
     if(P.every(p=>{
       const seen=new Uint8Array(p);seen[0]=1;let x=0,count=1;
       for(let i=0;i<3*b;i++){
         x=(x+(b<=i&&i<2*b?E:C+(1-i%2)*K))%p;
         if(!seen[x]){seen[x]=1;if(++count===p)return false;}
       }
       return true;
     }))L.push([E,C,K]);
   }
 }
 out.push(L);
}
if(JSON.stringify(out)!=="[[[39,14,5]],[[39,14,5],[39,4,7]],[[36,11,5]],[[96,11,17]],[[1053,178,175]],[[1869,94,355]]]")throw Error(JSON.stringify(out));
```
