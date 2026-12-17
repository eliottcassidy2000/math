# One failed reset inequality can generate exponentially many holes

The [last-hole theorem](https://github.com/eliottcassidy2000/math/blob/318c73e128ab7c7c03836aa1eb830653570eafb1/research/gilbreath-anchored-reset-exact-last-hole-and-height-envelope.md) describes the rightmost bad endpoint and worst height. Here is a sharp count of bad endpoints and components when just one inequality fails. This is a theorem for a supplied fixed even driver list, not a claim about the genuine right edges of all prime prefixes.

After subtracting the pinned odd endpoint c0, divide the remaining even input and even centers by two. Write d for a rescaled center. The final fold against 1 accepts the integer interval [0,h], h=(H+1)/2 for odd target cap H. Let U be the upper end of a suffix's acceptance hull and B⊆[0,U] its excluded inputs. Adding one center d in front raises the hull top to d+U and gives the exact hole set
```
[0,d−U−1] (if d>U),
union (d+B),
union {d−x : x in B, 1≤x≤d}.
```
The three pieces are disjoint: the first falls below the lower limit of the reflected copy, the third lies below d, and the second lies at or above d. In particular the count is max(d−U,0)+|B|+|B∩[1,d]|. The first term creates genuinely new holes; other terms duplicate old holes without raising their associated height.

Suppose exactly one center is deficient and exceeds its suffix upper end by L≥1 in these units. At that point there are L holes in one initial interval. If there are t≥1 preceding, nondeficient centers, there can be at most
```
2^(t−1) · (2L−1) bad endpoints, in at most 2^(t−1) intervals.
```
The first preceding fold takes the inverse image of a prefix interval and hence gives one interval; it has at most 2L−1 points because the hole x=0 can never give two inverse points. Every later nondeficient fold at most doubles both counts. If there are no preceding centers the counts are L points and one interval.

Every bound is attained: choose the first deficient center d=h+L with no other nonfinal suffix centers, then prepend centers equal to the current upper end successively. The first outer reflection forms one interior interval of 2L−1 holes. Later reflections duplicate all components, without clipping or merging: each old hole is strictly between 0 and the top; the two copies are separated at their center. No new inequality fails. The actual heights on duplicate holes are inherited unchanged by the fold. In particular for H=1 and L=1, all holes have height exactly 3. With t≥1 they lie at rescaled inputs 3,9,15,…,3·2^t−3, in a hull of length 3·2^t+1. Thus the bad-endpoint density tends to 1/6 on the odd endpoint lattice even though precisely one suffix inequality fails and the largest bad height stays 3.

## Replay

```js
const f=(A,x)=>{for(const d of A)x=Math.abs(x-d);return Math.abs(2*x-1);};
for(let h=1;h<=5;h++)for(let L=1;L<=5;L++){
 let A=[h+L],U=2*h+L;
 for(let t=0;t<=8;t++){
  const B=[];for(let x=0;x<=U;x++)if(f(A,x)>2*h-1)B.push(x);
  const n=B.filter((x,j)=>!j||x!==B[j-1]+1).length;
  if(B.length!==(t?(2*L-1)*2**(t-1):L)||n!==(t?2**(t-1):1))throw Error("amplification");
  if(h===1&&L===1&&B.some(x=>f(A,x)!==3))throw Error("height");
  A.unshift(U);U*=2;
 }
}
```
