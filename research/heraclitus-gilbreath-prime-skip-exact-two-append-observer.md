# The exact terminal observer on the 37 prime-skip fixture

Extend [the two-rail census](https://github.com/eliottcassidy2000/math/blob/9343736012b5a414ca7e3fa1fe4a72d3610ccedc/research/gilbreath-prime-skip-two-rail-quadratic-aperture.md). The seed has terminal 37 and right diagonal in half-gap units (4,1,0⁶,1). Generate the original 120 states on its two rails. **When testing what can be observed from those states, allow any increasing prime append whose leading apex is 1**, not just a continuation on either rail.

The 120 histories have 98 different terminal primes. There are 25 unordered pairs with the same terminal. Exactly 22 pairs are distinguished by the outcome of one prime append, two need exactly two, and one can never be distinguished by an all-safe prime continuation:

| Terminal | Hidden amplitudes, in order | Shortest distinguishing append | Final apex |
|---|---|---|---|
| 173 | 12, 11 | 191 then 257 | 1, 7 |
| 193 | 10, 7 | 211 then 239 | 5, 1 |
| 113 | 3, 2 | None: neither admits even a single safe prime append | |

Thus exactly 119 marked states remain after collapsing histories with the same terminal and identical whole languages of safe prime continuations. The information lost by retaining only the terminal prime is sometimes invisible even to its *entire* one-append aperture. This differs from a counterexample on the leading prime prefix: these are skipped-prime histories.

A separate exact register result: the least modulus allowing the amplitude to be recovered from its residue and the terminal is **10**. Absolute differences among same-terminal distinct amplitudes are precisely {1,3,4,5,6,7,8,9}. Each modulus from 2 to 9 divides one of those listed differences, while none is divisible by 10. Even if one only wants to recover the continuation language, the same lower bound holds: the lone equivalent pair differs by 1, and removing that pair loses no obstruction for any modulus ≥2. This is a scalar congruence result, not a lower bound on arbitrary terminal-dependent encodings.

## Exact inverse observer

To test a driver D, start with the allowed final half-heights {0,1}. Reverse its entries. Across b, replace a candidate y by b+y and, if nonnegative, b−y. This is the full inverse image of y under x↦|x−b| on nonnegative integers. Thus there is no imposed cap on h or missed high append. At a successful h, the new driver is the ordered list of h and all successive fold values. Finish with |2y−1| only when calculating the apex, not when storing the driver.

```js
const prime=x=>{if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;};
const driver=(a,d)=>[a,1,...Array(6+d).fill(0),1];
function fold(D,h){let A=[h];for(let b of D)A.push(Math.abs(A.at(-1)-b));return A;}
function heads(q,D){
  let S=new Set([0,1]);
  for(let b of [...D].reverse()){
    let T=new Set;
    for(let y of S){T.add(b+y);if(b>=y)T.add(b-y);}
    S=T;
  }
  return [...S].filter(h=>h>0&&prime(q+2*h)).sort((a,b)=>a-b);
}
let Q=[[37,4,0]], by=new Map;
for(let k=0;k<Q.length;k++){
  const [q,a,d]=Q[k];
  if(!by.has(q))by.set(q,[]);
  by.get(q).push([a,d]);
  for(let u of [a-1,a+1])if(u>0&&prime(q+2*u))Q.push([q+2*u,u,d+1]);
}
let count=[0,0,0], diff=new Set, exceptional=[];
let xor=(U,V)=>[...new Set([...U,...V])].sort((a,b)=>a-b)
  .find(h=>U.includes(h)!==V.includes(h));
for(let [q,R] of by)for(let i=0;i<R.length;i++)for(let j=0;j<i;j++){
  const [a,d]=R[j],[b,e]=R[i],D=driver(a,d),E=driver(b,e);
  const U=heads(q,D),V=heads(q,E);
  diff.add(Math.abs(a-b));
  if(xor(U,V)!==undefined){count[1]++;continue;}
  if(!U.length){count[0]++;exceptional.push([q,a,b,null]);continue;}
  let reply;
  for(let h of U){
    let p=q+2*h,L=fold(D,h),R=fold(E,h),g=xor(heads(p,L),heads(p,R));
    if(g!==undefined){
      reply=[p,p+2*g,Math.abs(2*fold(L,g).at(-1)-1),Math.abs(2*fold(R,g).at(-1)-1)];
      break;
    }
  }
  if(!reply)throw Error("missing next-depth distinction");
  count[2]++;exceptional.push([q,a,b,reply]);
}
if(Q.length!==120||by.size!==98||String(count)!=="1,22,2"||
   String([...diff].sort((a,b)=>a-b))!=="1,3,4,5,6,7,8,9"||
   JSON.stringify(exceptional)!=="[[113,3,2,null],[173,12,11,[191,257,1,7]],[193,10,7,[211,239,5,1]]]")
  throw Error(JSON.stringify([count,exceptional]));
```
