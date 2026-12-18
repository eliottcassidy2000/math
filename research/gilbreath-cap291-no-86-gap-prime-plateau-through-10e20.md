# Cap-291 actual-prime cutoff is at most 85 through 10^20

Expand the [88-gap finite-height exclusion](https://github.com/eliottcassidy2000/math/blob/59e317a5bae411f2f49af5b41d593b83f1f688b5/research/gilbreath-cap291-no-88-gap-prime-plateau-through-10e20.md) by retaining every 86- and 87-gap all-wheel word, not only prefixes of longer words. The existing full-wheel census rules out all height pairs other than (15,159) and (15,162) at these lengths.

    half-gaps    (15,159)    (15,162)    starts after CRT    through 1009
         87           102           24           9,500,650               0
         86           122           32          15,198,319               0

The exact CRT screen gives the counts above for start >1009 and ≤10^20. It uses the physical start throughout, refining by a nonnegative lift until the modulus exceeds the ceiling, then vetoing each retained representative by the remaining primes through 1009. A direct consecutive-prime check at every smaller odd prime is empty at length 86. Consequently any high alternating plateau of half-gap cap ≤291 starting at an odd prime ≤10^20 has at most **85 half-gaps**. This does not establish attainment, affect the separate length-96 bound through 10^23, or address Gilbreath's leading boundary.

## Replay

Load `wheel` from the [all-wheel census](https://github.com/eliottcassidy2000/math/blob/cf0efc0b43d95fc8e8c164f6c3f8d1b3b03ab14b/research/gilbreath-cap291-all-wheel-96-and-finite-prime-exclusion.md) and `testWords` from the linked 88-gap exclusion, then run:

```js
const P=[5,7,11,13,17], E=[19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103];
for(const [N,l,r,K] of [[87,102,24,9500650],[86,122,32,15198319]]){
 const A=wheel(48,5,96,P,E,N,N).stats?.words??[];
 const B=wheel(49,5,97,P,E,N,N).stats?.words??[];
 const z=testWords([...A,...B],10n**20n,1009);
 if(A.length!==l||B.length!==r||z.count!==K||z.surv.length)throw Error('bounded height scan '+N);
}
const C=new Uint8Array(60000);
for(let p=2;p*p<C.length;p++)if(!C[p])for(let k=p*p;k<C.length;k+=p)C[k]=1;
const odd=[];for(let p=3;p<C.length;p+=2)if(!C[p])odd.push(p);
for(let k=0;odd[k]<=1009;k++){
 const G=Array.from({length:86},(_,j)=>(odd[k+j+1]-odd[k+j])/2);
 const h=Math.max(...G),D=G.slice(1).map((g,j)=>Math.abs(g-G[j]));
 if(h<=291&&D.every((d,j)=>d===D[j%2])&&2*Math.abs(D[1]-D[0])>=h)throw Error('small prime survivor');
}
```
