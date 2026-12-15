# Twenty-four fixed interval sums are necessary at eight million primes

The [essential-cut calculation](https://github.com/eliottcassidy2000/math/blob/07fc972006a104251abe0342a43ee25607e1ea80/research/gilbreath-cap-six-interval-sum-cut-budget.md) gives 45 essential cuts and an explicit 24-query bank on the capped eight-million-prime fixture. **Twenty-three cannot work.** This lower bound is for fixed contiguous integer counts of normalized success bits, with the cap and parity supplied.

Represent each interval query by an edge between its two prefix-count cuts. A connected component lets the transcript recover differences between its prefix counts but not a common offset. In particular, if {a,b} is an isolated two-vertex component, adding +1 (or −1) to the two prefix coordinates changes the normalized bits by a signed sum of endpoint swaps. This preserves every queried count. At exterior cuts the corresponding change is just the one adjacent bit. The ambient fixture extends far beyond the last relevant column, but for testing a component of two essential cuts at the latest cut we can use the exterior-style flip on the relevant bits: its full change on the first ignored bit just outside the relevant region remains legal and irrelevant to safety. Equivalently one may keep that bit and explicitly require its 0/1 feasibility; it is free and absent from all requirements.

Call a pair usable if neither sign of this change maps a safe binary row to an unsafe one. The exact finite test is particularly small. For each sign, put the initial bit to one at changed negative positions and zero at changed positive positions. For each candidate failed interval I after the change, discard it if a positive position lies inside I. Otherwise set every remaining free initial bit outside I to one, the free bits inside I to zero, and check whether all clauses hold initially. This is exact by monotonicity. The tested essential-cut pairs that survive consist only of (0,2) and pairs with one endpoint in 6,…,24 and the other at least 34. Their matching number is at most 20 (the nineteen small endpoints plus the one separate pair).

If 23 queries covered the 45 essential cuts, their 46 endpoint incidences have only one spare. Thus at least 44 essential cuts have degree one, with at most one extra vertex or one essential vertex of degree two. At most two edges are incident to the possible degree-two vertex, and at most one edge is incident to a possible extra vertex, with these scenarios mutually exclusive. Hence at least 21 edges must be isolated pairs of essential cuts. All would have to be usable and disjoint, but the matching upper bound is only 20. This contradicts 23 queries; the explicit 24-query bank is therefore optimal.

The background cap at depth 171 is a premise from the cited finite replay, not an infinite prime-height conclusion. The present cut-pair check is entirely on the pinned antichain of normalized clauses and does not enumerate actual prime alternatives.

~~~js
const I=[[0,1],[1,2],[2,4],[3,5],[4,34],[5,35],[6,36],[7,165],[8,817],[9,1252],[10,1253],[11,1254],[12,2719],[13,2720],[14,46622],[15,46623],[16,94994],[17,94995],[18,584515],[19,895344],[20,895345],[21,895346],[22,1451691],[23,1451692],[24,1451693]],N=1451693;
const C=[...new Set(I.flat().filter(x=>x!==1))].sort((a,b)=>a-b);
function bad(a,b){for(let s of [-1,1]){let d=new Map();for(let [x,v] of [[a-1,s],[a,-s],[b-1,s],[b,-s]])if(x>=0&&x<N)d.set(x,(d.get(x)||0)+v);for(let [x,v] of d)if(!v)d.delete(x);
for(let [l,r] of I){if([...d].some(([x,v])=>x>=l&&x<r&&v>0))continue;
let safe=I.every(([i,j])=>{let used=false;for(let [x,v] of d)if(x>=i&&x<j&&v<0)used=true;if(used)return true;let len=j-i-Math.max(0,Math.min(r,j)-Math.max(l,i));for(let x of d.keys())if(x>=i&&x<j&&(x<l||x>=r))len--;return len>0});if(safe)return true;
}}return false;}
const pairs=C.flatMap((a,i)=>C.slice(i+1).filter(b=>!bad(a,b)).map(b=>[a,b]));
if(C.length!==45||pairs.some(([a,b])=>!((a===0&&b===2)||(a>=6&&a<=24&&b>=34))))throw Error('unsafe pair escaped');
console.log({essential:C.length,safeEdges:pairs.length,matchingUpper:20});
~~~
