# Cap-291 actual-prime upper bound 83 through 10^20

The [85-gap packet sieve](https://github.com/eliottcassidy2000/math/blob/4a819e5f06f7eb0b8b90b2eee17ee7998fa57475/research/gilbreath-cap291-last-digit-crt-packets-actual-upper84.md) extends to all 84-gap words, not just the truncations of known longer words. The [all-wheel census](https://github.com/eliottcassidy2000/math/blob/cf0efc0b43d95fc8e8c164f6c3f8d1b3b03ab14b/research/gilbreath-cap291-all-wheel-96-and-finite-prime-exclusion.md) rules out any additional height pairs at 84. The 84-gap search yields 158 words at heights (15,159) and 94 at (15,162). The CRT sub-banks leave 29,453,143 starts above 1009 through 10^20; the ten packet guards leave 818, and the remaining primes through 1009 eliminate every one. The direct check at starts at most 1009 is also empty. Thus the true upper bound for these high alternating prime plateaux is now **83** through 10^20. Attainment of 83 is not asserted.

## Replay

Use `wheel` from the all-wheel census and `bankSieve` from the packet note. In the recursive case of `dfs`, rename the locally destructured `w` to `wi` and use `r+wi*BigInt(k)` there; otherwise that declaration shadows the final CRT place value in the leaf case in JavaScript. With this correction, the 85-gap run reproduces the published 20,641,000 and 480 counts. This is a replay scoping fix, not a change to the sieve inequalities. Then run:

```js
const P=[5,7,11,13,17],E=[19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103];
const N=84;
const l=wheel(48,5,96,P,E,N,N).stats?.words??[],r=wheel(49,5,97,P,E,N,N).stats?.words??[];
const z=bankSieve([...l,...r],10n**20n,1009);
if(l.length!==158||r.length!==94||z.count!==29453143||z.probes!==818||z.surv.length)throw Error("84 frontier");
const flag=new Uint8Array(60000);
for(let p=2;p*p<flag.length;p++)if(!flag[p])for(let k=p*p;k<flag.length;k+=p)flag[k]=1;
const odd=[];for(let p=3;p<flag.length;p+=2)if(!flag[p])odd.push(p);
for(let k=0;odd[k]<=1009;k++){
 const G=Array.from({length:N},(_,j)=>(odd[k+j+1]-odd[k+j])/2);
 const H=Math.max(...G),D=G.slice(1).map((g,j)=>Math.abs(g-G[j]));
 if(H<=291&&2*Math.abs(D[1]-D[0])>=H&&D.every((d,j)=>d===D[j%2]))throw Error("small start");
}
```
