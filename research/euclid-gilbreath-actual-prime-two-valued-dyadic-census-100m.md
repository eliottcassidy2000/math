# Two actual hot depth-eight prime blocks below 100 million

The [short-gap wheel constructions](https://github.com/eliottcassidy2000/math/blob/75c693b0bc04b5e4c149ba3b0aca4b4995b83fc8/research/euclid-gilbreath-shortened-final-run-exact-marked-arc-envelope.md) do not ensure prime adjacency. Here replace wheel admissibility with an ordinary exact prime sieve. For each dyadic depth t, look at consecutive blocks of t+1 gaps with precisely two gap lengths, both even. The absolute-difference apex is positive iff the first and last gaps differ in such a block. Count oriented windows once at their actual starting prime.

**Every hot depth-eight two-valued block whose ending prime is ≤100,000,000:**
- Start **45,105,337**, end **45,105,481**, gaps (6,24,24,6,24,6,6,24,24), apex 18. Four short gaps.
- Start **47,941,429**, end **47,941,507**, gaps (12,6,12,12,6,6,6,12,6), apex 6. Five short gaps.

Both lists were separately checked by trial division of every integer in their full intervals, and both apexes were checked by iterating the absolute differences. In particular the count at depth eight with exactly two short gaps was zero for *every* long-gap value in this range, even though the unrestricted admissible wheel permits B=30. There are no hot depth-16 or depth-32 two-valued blocks in the same finite range. Maximum observed prime gap in the sieve was 220. This is the actual-prime side of [atlas C13](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), not a leading-wall bound or an asymptotic result.

At depth four the counts by short count 1,2,3,4 are respectively 12,708,1089,4. The two depth-eight blocks differ in the proportion of short marks, so the observed threshold was not dictated by just one symmetric wheel phase.

## Reproduction

```js
const N=100_000_000, bits=new Uint32Array((N>>>6)+1);
const set=n=>bits[n>>>6]|=1<<((n>>>1)&31), bad=n=>bits[n>>>6]&(1<<((n>>>1)&31));
for(let p=3;p*p<=N;p+=2)if(!bad(p))
 for(let j=p*p;j<=N;j+=2*p)set(j);
const J=[4,8,16,32], rows={}, samples={};
let prev=2, ring=new Uint32Array(64), z=0,max=0;
for(let p=3;p<=N;p+=2)if(!bad(p)){
 let gap=p-prev;prev=p;max=Math.max(max,gap);ring[z&63]=gap;z++;
 for(let t of J){
  if(z<=t)continue;
  let l=z-t-1,x=ring[l&63],y=gap;if(x===y||x%2||y%2)continue;
  let A=Math.min(x,y),B=Math.max(x,y),i=l+1,k=1,span=x+y;
  for(;i<z-1;i++){
   let v=ring[i&63];if(v===A)k++;else if(v!==B)break;span+=v;
  }
  if(i!==z-1)continue;
  const key=t+":"+k;rows[key]=(rows[key]||0)+1;
  if(!samples[key]||B<samples[key].B)
   samples[key]={A,B,start:p-span,end:p,word:Array.from({length:t+1},(_,j)=>ring[(l+j)&63])};
 }
}
console.log({max,rows,samples});
```
