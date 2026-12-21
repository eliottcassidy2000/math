# The 37 failing nine-gap quotient states are 37 individual tapes

[Shannon's terminal-state quotient at prime 199](https://github.com/eliottcassidy2000/math/blob/1fa1a40a3e3bb40cba6d1f73f0ca3d90b2718046/research/shannon-gilbreath-exact-terminal-quotient-span-semiring.md) counts states and attainable spans, not input tuples. In its positive nine-gap simplex of span ≤29, **each of the 37 failing quotient states has exactly one input tape in the entire simplex**. There is one bad tape of span 27, eight of span 28 and twenty-eight of span 29. The span-27 tape is
```
(1,1,1,1,19,1,1,1,1).
```
It exits at (1,1,1,1,2,1,1,0,1). Thus pinning span 29 retains 28 actual bad tapes, not merely 28 kinds of failures. The inverse search never expands the good-state fibers or assumes that the full quotient is injective.

## The exact backward recurrence

Let c=(x,y₁,…,y_(k−1)) be the terminal vector of a row formed by prepending x. The candidate terminal vector u of its suffix has coordinates
```
u_i = c_i + c_(i+1)   or   c_i − c_(i+1) ≥ 0
```
using zero-based indices on c. Keep the minus case only when it exists and differs from the plus case. This is exactly the inverse of y_(i+1)=|u_i−y_i| (with y₀=x). The first input x must be positive. Each remaining candidate u represents a disjoint set of suffixes because any suffix has a unique terminal vector. Thus the count for (c,s) is the sum of counts for (u,s−x), starting from the empty row at span zero. Memoize only the inverse states actually visited. The forward support is independent exact arithmetic: it identifies all bad states and rules out failures at other spans.

## Replay against the pinned forward census

Use the functions transport, quotientMasks and the literal edge from the source, with R=quotientMasks(9,29). Then run:
```js
const cache=new Map();
function ways(c,s){
 if(!c.length)return +(s===0);
 const x=c.charCodeAt(0);if(!x||x+c.length-1>s)return 0;
 const key=c+"!"+s;if(cache.has(key))return cache.get(key);let total=0;
 function prev(i,u){
  if(i+1===c.length){total+=ways(u,s-x);return;}
  const a=c.charCodeAt(i),b=c.charCodeAt(i+1);
  prev(i+1,u+String.fromCharCode(a+b));
  if(b&&a>=b)prev(i+1,u+String.fromCharCode(a-b));
 }
 prev(0,"");cache.set(key,total);return total;
}
const counts=[0,0,0];let bad=0;
for(const [c,m] of R.states){
 if(transport(c,edge).every(x=>x<=1))continue;
 bad++;let sum=0;
 if((m&((1<<27)-1))!==0)throw Error("earlier failing span");
 for(let s=27;s<=29;s++){
  const w=ways(c,s);if(!!w!==!!(m>>>s&1))throw Error("support");
  counts[s-27]+=w;sum+=w;
 }
 if(sum!==1)throw Error("bad fiber not a singleton");
}
if(bad!==37||String(counts)!=="1,8,28")throw Error("counts");
```
The finite unsafe simplex is now counted in input space. This does not claim those hypothetical tapes are consecutive primes or that the true prime edge fails.
