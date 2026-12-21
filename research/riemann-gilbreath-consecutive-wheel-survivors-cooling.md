# Fixed-wheel survival and fixed-wheel adjacency give different tests

The [wheel-admissible collapse](./euclid-gilbreath-dyadic-mass-collapse-through-any-wheel.md) selects endpoints that survive, not necessarily consecutive survivors. If one instead takes **every** wheel survivor in order, there is a canonical periodic gap tape. Its absolute-difference dynamics can be tested simultaneously for every phase by evolving cyclic rows.

For primorial wheels ending at 3,5,7,11,13,17,19, the exact first cyclic row with amplitude at most one is respectively **1,2,14,15,21,36,40**. Row zero counts positive half-gaps, including the wrap gap. Since a binary row stays binary, each computed horizon is a uniform bound over every starting residue and every sufficiently long consecutive-survivor prefix for that wheel. This does not give an analogous horizon for consecutive primes: skipping composite survivors changes the input gap by summing multiple short gaps, and absolute difference does not commute with this merging.

The arithmetic tensor structure after entry is literal: on a wheel with L survivors, take the binary row in F2[z]/(z^L−1); one more row is multiplication by 1+z, up to reversing the cyclic coordinate. Writing L=2^a m with m odd, z^L−1=(z^m−1)^(2^a): the (z−1)-primary component dies in at most 2^a steps; multiplication is invertible on the other components. Thus the 6/30 wheel paths necessarily die after binary entry, while longer wheels have cyclic state spaces that permit nonzero periodic tails. This does not assert that a specific row has nonzero projection onto those components.

Replay:
```js
const primes=[2,3,5,7,11,13,17,19], answer=[];
let M=2;
for(let k=1;k<primes.length;k++){
 M*=primes[k];
 const bad=new Uint8Array(M+1);
 for(const p of primes.slice(0,k+1))for(let n=p;n<=M;n+=p)bad[n]=1;
 const V=[];for(let n=1;n<M;n++)if(!bad[n])V.push(n);
 let a=Uint16Array.from(V.map((v,i)=>((V[i+1]??M+1)-v)/2)), b=new Uint16Array(a.length);
 let depth=0;
 while(a.some(x=>x>1)){
  if(depth++>=200)throw Error("no binary row within the test limit");
  for(let i=0;i<a.length;i++)b[i]=Math.abs(a[i]-a[(i+1)%a.length]);
  [a,b]=[b,a];
 }
 answer.push([M,V.length,depth]);
}
console.log(answer);
// [6,2,1], [30,8,2], [210,48,14], [2310,480,15],
// [30030,5760,21], [510510,92160,36], [9699690,1658880,40]
```
