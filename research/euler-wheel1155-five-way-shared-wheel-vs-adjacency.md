# The five-way primitive has one common wheel lift but no common adjacency lift

For the [first primitive five-way fourth-row fiber](https://github.com/eliottcassidy2000/math/blob/be889ae7313cd9d565c917dbe1e91771880745a1/research/hadamard-gilbreath-wheel1155-first-primitive-five-global-phase.md), the five sets of cumulative **full** offsets have a union of 19 sites. That union is admissible: it omits a residue mod every prime. All five raw words therefore survive *together* on any finite wheel extending wheel 1155, at one common CRT start congruent to 1066 mod 1155. In particular no choice of further divisibility tests can guarantee that these five alternatives have distinct wheel-survival outcomes at every start. This does not contradict the [individual adjacency guard banks](https://github.com/eliottcassidy2000/math/blob/18e4f09326f453a5831d45e4a65e5c70a41474fd/research/hadamard-gilbreath-wheel1155-five-way-adjacency-guards.md): there cannot be a shared guard bank covering the skipped sites of two different words while allowing both retained sets, because some site skipped by one is retained by the other.

Once membership in the actual path is available as a named read, the exact fixed-read cost to identify which of the five words occurred is **three**. There are exactly **24** optimal three-site banks. Every one chooses one member independently from each of:
```
{6,10}, {48,52}, {18,28,42,46,60,70}.
```
The first two pairs read the two original binary choices. Their values also match one of the four product paths on the bypass; the third read distinguishes that fifth path. Two Boolean answers cannot distinguish five words. For adaptive reads the worst-case is still three, but one can read a bypass-only location such as 18 first: if it is present, the bypass is identified immediately, otherwise two reads separate the four glued paths. The optimum total depth under a uniform choice of the five words is 13/5, achieved by leaf depths (1,3,3,3,3), equivalently (2,2,2,3,3) for a different tree.

These are reads of path membership, not presumed standalone primality observations unless the candidate path is known to come from consecutive primes. The finite wheel lift says nothing about previous prime history or real prime realization.

```js
const W=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"];
const X=W.map(w=>{let x=0;return [0,...[...w].map(g=>x+=2*+g)];});
const U=[...new Set(X.flat())].sort((a,b)=>a-b);
if(U.length!==19||[2,3,5,7,11,13,17,19].some(p=>new Set(U.map(x=>x%p)).size===p))throw Error("admissibility");
if(U.some(x=>[3,5,7,11].some(p=>(1066+x)%p===0)))throw Error("frame");
const L=[];for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++)for(let k=j+1;k<U.length;k++){
 let a=[U[i],U[j],U[k]];
 if(new Set(X.map(v=>a.map(x=>+v.includes(x)).join())).size===5)L.push(a);
}
if(L.length!==24||L.some(a=>[[6,10],[48,52],[18,28,42,46,60,70]].some(b=>!b.some(x=>a.includes(x)))))throw Error("read bank");
```
