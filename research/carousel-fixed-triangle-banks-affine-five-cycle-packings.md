# Fixed circular-order reads: a quadratic construction from affine five-cycles

The [seven-name exact fixed bank](https://github.com/eliottcassidy2000/abstract-structures/blob/ebb6f482aa9c127072ddf08d4f9df8c76c757fe7/research/carousel-seven-names-exact-unrestricted-fixed-triangle-bank.md) saves one read over a fixed anchor. The [unbased word square](https://github.com/eliottcassidy2000/math/blob/80324472452f92b69f87c2df7d20b650b1d8c931/research/littlewood-pentagon-square-unbased-circular-order.md) explains why a named triangle read is available even when the starting point is lost. Here are an exact smaller case, an infinite construction with **quadratic savings**, and a necessary condition on every bank. This is for fixed noiseless physical triples; adaptive and pooled reads are different.

## A protected five-cycle saves one bit

Cut every circular order at the same new name 0. Relative differences of the order of the other m names give a binary graph on those m vertices: an edge means the pair reverses between the two orders. In the first order orient every difference edge forwards. This is a transitive orientation: if x→y→z are difference edges, the second order places z before y before x, so xz is also a difference edge. An induced C₅ is impossible, since there the two edges at each vertex would have to be oriented both in or both out, which cannot alternate around an odd cycle.

On a block B of five non-anchor names pick a five-cycle. Read the five chords using triples through 0. Also read four consecutive wedges of the cycle as ordinary triples, each with two cycle edges and the chord between the endpoints. In the homogeneous kernel the chords are zero and these four wedges force all five cycle bits equal. Exactly nine physical triples therefore leave either no difference or precisely the forbidden five-cycle on the block.

If the five-sets form a packing (intersections of size at most one), use this construction independently in every block, and read all pairs outside the blocks through 0. The kernel is the direct sum of the named five-cycle vectors. Each nonzero combination contains an induced C₅ in at least one active block: other blocks cannot touch any of the ten pairs there. Thus the bank is injective, with `binom(m,2)−number_of_blocks` reads.

For m=5^k use all affine lines of F₅^k as the blocks. Every pair lies on exactly one line, so the exact size of this bank is `(9/10)binom(m,2)`. It uses 270 reads for 26 total names instead of 300 anchored reads, and 6,975 for 126 names instead of 7,750. These are upper bounds, not claims of optimality at those sizes. The packing is a precise reason why the one-bit saving in the seven-name example need not stay one as the name set grows.

## Six names: exact optimum nine

With five non-anchor names the exhaustive local difference census has 1,012 of the 1,024 graphs: the only missing ones are the twelve labeled five-cycles. This small fact is replayed below by all pairs of linear orders on five labels. Every missing vector has odd weight, so the kernel of an injective bank has dimension at most one: two different nonzero elements would XOR to a nonzero even vector and hence an actual order difference. The ambient dimension is ten, making nine necessary. The protected five-cycle meets that bound. The same census restricted to any four labels gives every graph and so explains why the first possible saving is at six total names.

## A necessary condition in every size

For any name v, the **link graph** on the other names (edge xy when vxy is queried) must be connected. Otherwise let a nonempty proper subset S form a union of components, place S consecutively, and move v from immediately before the block to immediately after it, leaving all other names in order. Exactly the triples vxy crossing the cut S|S^c would distinguish the two circular orders: triples not containing v are unchanged, and triples with both x,y on the same side are unchanged. No queried triple detects the move. Summing the n link-size bounds gives
`fixed reads ≥ ceil(n(n−2)/3)`.
The same witness gives minimum edge-connectivity f+1 of every link for correcting f erasures, or 2f+1 for correcting f wrong reports in a fixed bank. Connectivity alone is not claimed sufficient.

This gives a reusable distinction between an induced-cycle obstruction on the kernel and a named link-cut obstruction on the measurements. Neither a general optimum nor a transfer from cyclic order to prime-gap descent is asserted.

```js
function six(){const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(y=>[x,...y])):[[]];
const V=perms([0,1,2,3,4]).map(v=>E.reduce((a,[i,j],k)=>a|((v.indexOf(i)<v.indexOf(j))<<k),0));
const D=new Set();for(const a of V)for(const b of V)D.add(a^b);
for(let w=0;w<1024;w++){let d=Array(5).fill(0);E.forEach(([i,j],k)=>{if(w>>k&1){d[i]++;d[j]++;}});if(D.has(w)===d.every(x=>x===2))throw Error("six-name kernel");}
return D.size;}
function lines(k){let n=5**k,seen=new Set(),cnt=0;function pt(a,b,t){let v=0;for(let i=0;i<k;i++){v+=((a%5+t*(b%5))%5)*5**i;a=Math.floor(a/5);b=Math.floor(b/5);}return v;}
for(let a=0;a<n;a++)for(let b=1;b<n;b++){const S=Array.from({length:5},(_,t)=>pt(a,b,t)).sort((x,y)=>x-y);if(S[0]!==a||S[1]!==pt(a,b,1))continue;cnt++;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let key=S[i]*n+S[j];if(seen.has(key))throw Error("duplicate pair");seen.add(key);}}
if(seen.size!==n*(n-1)/2||cnt*10!==seen.size)throw Error("pair cover");return [n,cnt,9*cnt];}
console.log({six:six(),banks:[1,2,3].map(lines)});
```
