# A two-symbol reset can be exponentially longer than the unrestricted logarithmic budget

Use the [controlled prime-wall fold](https://github.com/eliottcassidy2000/math/blob/fe9a5f8bbacef3f147b3f02caa9d2513341439a8/research/littlewood-gilbreath-controlled-reset-alphabet-gcd.md), f_b(y)=max(y−b,b−y−1) on states 0,...,r−1. For the restricted alphabet {r−1,r}, with r≥2, the exact shortest word taking every state to zero has length 2r−3. On the unrestricted alphabet {0,...,r}, the exact length is ceil(log2 r). The analogous block reset for alphabet {r−g,r}, where g is a proper divisor of r, has exact length 2(r/g)−3.

## Proof

Let R(y)=r−1−y and D(y)=max(y−1,0). The two actual letters apply R and D∘R. Instead of keeping the image in the original coordinates after every step, undo the common reflection at each odd step: the image after t steps is expressed in coordinates R^t. In those coordinates each step is either the identity or a one-notch move. The move at even steps is D, and that at odd steps is U=R∘D∘R=min(y+1,r−1).

To finish at zero after even length, the transformed maximum must fall from r−1 to 0. Only the even moves can lower it and each lowers it by at most one, so at least r−1 even steps are necessary (length at least 2r−2). For an odd-length finish, the transformed minimum must rise from 0 to r−1, which needs at least r−1 odd steps (length at least 2r−3). Choose the smaller letter on odd steps and the larger letter on even steps; at length 2r−3 the transformed interval has risen all the way to {r−1}, giving the original state {0}. For g dividing r, use the exact g-block quotient; each letter transports a whole block bijectively, so the quotient reset time is precisely the block reset time.

For general coprime 1≤a<r, exact breadth-first search on reachable intervals gives the same candidate pattern l(a,r)=r+a−2 for 2≤r≤100. This is a finite computation and not asserted for all a. It recovers both a=1 (repeat the unit r−1 times; the cardinality can drop by at most one per unit and not at all under R) and the proved a=r−1 extremum. The replay uses fold extrema, not an exponential set of initial wall states.

~~~js
const gcd=(x,y)=>y?gcd(y,x%y):x;
function shortest(a,r) {
  const Q=[[0,r-1,0]], seen=new Set([r-1]);
  for(const [l,h,d] of Q) {
    if(h===0)return d;
    for(const b of [a,r]) {
      const f=x=>Math.max(x-b,b-x-1);
      const lo=l<=b && h>=b-1 ? 0 : Math.min(f(l),f(h));
      const hi=Math.max(f(l),f(h)), key=r*lo+hi;
      if(!seen.has(key)){seen.add(key);Q.push([lo,hi,d+1]);}
    }
  }
  return Infinity;
}
for(let r=2;r<=100;r++)for(let a=1;a<r;a++)
  if(gcd(a,r)===1 && shortest(a,r)!==r+a-2)throw Error([a,r]);
~~~

Like the [controlled Rule 30 reset lengths](https://github.com/eliottcassidy2000/abstract-structures/blob/55b34919657618d5241f9ae6d6bec6c4feb163f0/abstract-concepts/rule30-nine-layer-reset-sharp-prefix.md), the proof separates two notions: existence and length of a reset under a named alphabet, versus occurrence in the actual trajectory. The latter is not supplied by this argument.
