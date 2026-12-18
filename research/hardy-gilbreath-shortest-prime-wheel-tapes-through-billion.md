# The four span-65 tapes through one billion

[Shannon's shortest jointly wheel-admissible pairs](https://github.com/eliottcassidy2000/abstract-structures/blob/0ba179908232e9306a0e0a45f38888f60a5b1b1f/abstract-concepts/gilbreath-cubic-moment-tied-joint-wheel-minimum-65.md) have one prime realization below 100 million. The same is true below one billion. This is a targeted search for **those four exact shapes**, not a billion-range census of arbitrary width-seven moment collisions.

| Half-offset shape | Origins with eight prime marks | Origins with no intervening primes |
|---|---:|---|
| (0,2,15,18,29,32,54,65) | 61 | none |
| (0,2,14,20,27,33,54,65) | 104 | none |
| Reflection of first | 71 | none |
| Reflection of second | 92 | 38,952,037 |

Origins at least 17 whose final mark is at most 10^9 are included. For an earlier odd origin the only admissible primes to try are 3,5,7,11,13; direct trial division eliminates all four shapes there. There are 328 all-marked-prime placements and 327 with at least one intervening prime. The follow-up work found both unrestricted (ties allowed) actual-prime collisions above the cutoff: [Heraclitus's original orientation](https://github.com/eliottcassidy2000/math/blob/e33f8d1becf71f6bf8416aa365b67ebc67c70393/research/heraclitus-gilbreath-actual-width-seven-cubic-moment-collision.md) at starts 1,594,307,983 and 2,323,424,293, and [Shannon's reflected orientation](https://github.com/eliottcassidy2000/abstract-structures/blob/467eaf5c3009c87902387247f2f78c7d624521e2/abstract-concepts/gilbreath-actual-prime-cubic-moment-collision-span65.md) at 38,952,037 and 8,222,928,667. The strict case is separate and unresolved.

## Replay

Precompute origin classes modulo 30030 that avoid small prime divisors at every mark. A segmented odd sieve labels the marks and every intermediate odd site, with an extra 140-wide overlap at right boundaries.

```js
function hunt(N){
const A=[0,2,15,18,29,32,54,65],B=[0,2,14,20,27,33,54,65],R=x=>x.map(t=>65-t).reverse();
const shapes=[A,B,R(A),R(B)],root=Math.ceil(Math.sqrt(N)),P=[];
for(let p=3;p<=root;p+=2){let z=true;for(let q of P){if(q*q>p)break;if(p%q===0){z=false;break;}}if(z)P.push(p);}
const step=1<<22, out=[[],[],[],[]],allprime=[0,0,0,0];
let wheel=30030, banks=shapes.map(x=>{let z=[];for(let i=1;i<wheel;i+=2)if([3,5,7,11,13].every(p=>x.every(t=>(i+2*t)%p)))z.push(i);return z;});
for(let L=0;L<N;L+=step){
 const U=Math.min(N+1,L+step+140),S=new Uint8Array((U-L+1)>>1);
 for(let p of P){let k=Math.max(p*p,Math.ceil(L/p)*p);if(!(k&1))k+=p;for(;k<U;k+=2*p)S[(k-L)>>1]=1;}
 for(let k=0;k<4;k++){
  const sh=shapes[k],res=new Set(sh);
  for(let g=Math.floor(L/wheel)*wheel;g<Math.min(L+step,N);g+=wheel)for(let r of banks[k]){
   let p=g+r;if(p<Math.max(L,17)||p>=L+step||p+130>N)continue;
   if(!sh.every(x=>!S[((p-L)>>1)+x]))continue;allprime[k]++;
   let z=true;for(let i=0;i<=65;i++)if(!res.has(i)&&!S[((p-L)>>1)+i]){z=false;break;}
   if(z)out[k].push(p);
  }
 }
 if((out[0].length&&out[1].length)||(out[2].length&&out[3].length))return {scannedThrough:Math.min(N,L+step-1),out,allprime,shapes};
}
return {scannedThrough:N,out,allprime,shapes};
}
const result=hunt(1000000000);
if(JSON.stringify(result.allprime)!=="[61,104,71,92]"||JSON.stringify(result.out)!=="[[],[],[],[38952037]]")throw Error(JSON.stringify(result));
console.log(result);
```
