# Two lies on a marked Pascal tetrahedron: 14 fixed or 10 adaptive

Start with the [ten coefficient reads in the known-component model](https://github.com/eliottcassidy2000/math/blob/5768862c3be4521083aad242def9eba94e7d53d9/research/gilbreath-pascal-tetrahedral-component-exact-read-budgets.md). The six hidden edges have six equality predicates and four vertex probes. The **single** copy of this bank does not handle two wrong bits: its minimum Hamming distance is four. Now supply a second, separately readable equality address for each edge, as in a mixed coefficient/output bank. Each of the 16 supplied addresses may be read at most once. Then the sharp budgets against two lies are **14 fixed or 10 adaptive**. This theorem is for the specified inventory; it does not assume or count any further output or coefficient replicas in the ambient Pascal array.

With all sixteen addresses, adjacent edges differ on two vertex probes and four equality reads, so their distance is six. Opposite edges differ on all four vertex probes and four equality reads, so their distance is eight. A fixed bank must keep every adjacent-edge distance at least five. Two omitted equality reads for opposite edges are compatible, since no adjacent pair differs on both. Two omitted equality reads for the same or adjacent edges are incompatible. An omitted vertex probe and an omitted equality read for edge e are incompatible: pick an adjacent mate of e differing at that vertex, which always exists. Any two omitted distinct vertex probes are also incompatible: use two edges from a common third vertex to the omitted vertices. Thus exactly the 3 opposite edge pairs, times 2 choices of physical copy per edge, give the 12 optimal banks. Three omissions are impossible because at most two edges can be pairwise opposite.

For adaptive reads, the two-lie sphere bound requires 6(1+h+binom(h,2))≤2^h, so h≥8. The exact bounded-depth recurrence below excludes 8 and 9 and constructs a length-10 decision tree by retaining each successful query. It tracks possibilities by the exact number of lies used, and a ternary inventory digit 0,1,2 for each of the first six predicates; the vertex probes have binary inventory. Distinct hidden edges must explain disjoint answer transcripts. At any state the number still required is |A|(1+h+binom(h,2))+|B|(1+h)+|C|, justifying the prune. Early stopping may be padded with available reads, which does not break that necessary bound.

```js

const E=[3,5,6,9,10,12], T=[3,5,6,9,10,12,7,11,13,14];
const M=T.map(t=>E.reduce((s,e,i)=>s|((t&e)===e?1<<i:0),0));
const P=T.map((t,i)=>i<6?3**i:3**6*2**(i-6));
const have=(r,i)=>Math.floor(r/P[i])%(i<6?3:2);
const init=2*P.slice(0,6).reduce((a,b)=>a+b,0)+P.slice(6).reduce((a,b)=>a+b,0);
const ct=Array.from({length:64},(_,i)=>i.toString(2).replace(/0/g,"").length);
let mem=new Map();
function f(a,b,c,r,h){
 let z=a|b|c;if(ct[z]<=1)return true;
 if(h<=0||ct[a]*(1+h+h*(h-1)/2)+ct[b]*(h+1)+ct[c]>2**h)return false;
 let key=((((r*64+a)*64+b)*64+c)*16+h);
 if(mem.has(key))return mem.get(key);
 for(let i=0;i<10;i++)if(have(r,i)){
  let m=M[i],n=63^m, rr=r-P[i];
  if(f(a&m,(b&m)|(a&n),(c&m)|(b&n),rr,h-1)&&f(a&n,(b&n)|(a&m),(c&n)|(b&m),rr,h-1)){mem.set(key,true);return true}
 }
 mem.set(key,false);return false;
}

if(f(63,0,0,init,8)||f(63,0,0,init,9)||!f(63,0,0,init,10))throw Error("budget");
```

The [distance spectrum](https://github.com/eliottcassidy2000/math/blob/036f5ebf71f832e4168f438ff9df911d6cff00f7/research/gilbreath-aligned-pascal-optimizer-distance-spectrum.md) is about full coefficient vectors, not this physical inventory. Here independent copies of the equality addresses expand a provably insufficient distance-four bank, but they do not change the role of the three opposite-edge pairs. This is local shape recovery, not the problem of finding the component or realizing it on actual prime gaps.
