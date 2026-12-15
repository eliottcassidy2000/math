# A rational torsion prism: exact fault prices and the separate lattice speed limit

Use the first curve in [Dujella's Z/2 × Z/8 table](https://web.math.pmf.unizg.hr/~duje/tors/z2z8.html). In the table coordinates, S=(-4581539664,2290769832) has order 2 and T=(2132310660,12167787556920) has order 8 with 4T≠S. The displayed rational addition replay checks that the 16 points iT+jS are distinct. It also finds only 10 inversion orbits by x, counting O separately: four points fixed by inversion and six pairs. The experiment uses the **unfolded** named points, not x-only labels.

Put an unknown bit on each point. A supplied contact reads the XOR of two bits across one generator edge (+T or +S, interpreted without orientation). The graph is the 8-prism C_8 □ K_2: two rail cycles and eight rungs. Queries are distinct and fixed. This is the same kind of two-arc contact as the [Petersen contact fault problem](https://github.com/eliottcassidy2000/math/commit/49f29cb07d5f149072c9b72b319537240d5356bf), not the four-arc switching-seam code.

## Three sharp prices

- To recover one named rung bit despite **one wrong query reply**, exactly **7** contacts suffice and are necessary.
- For one named rail bit under the same fault, the price is **11**.
- To recover *all* labels up to global flip, the prices are **16** with one visible erasure and **24** with one wrong reply.

A pair of input labelings differs by flipping some subset of vertices; its disagreements are exactly the selected edges crossing that cut. For a named contact, only cuts separating its two endpoints matter. Thus the distance must be at least three, equivalently the selected subgraph contains three edge-disjoint paths between those endpoints by Menger. On a rung use the direct contact and the two length-three alternates via the neighboring rungs. Triangle-freeness gives the matching lower bound. On a rail contact use the direct contact, the length-three alternate via the other rail, and the length-seven way round the original rail. For the lower bound, any path other than the direct edge projects to a walk on C_8; to cross between the target phases using their short phase boundary it must use the one corresponding edge on the other rail. At most one disjoint path can do that, and a path not using that phase boundary has length at least seven. If the direct contact is not selected, at least two of the three disjoint paths have length at least seven instead. This proves 11.

For all labels, a one-erasure bank needs 2-edge-connectivity and hence degree at least two at all vertices, so at least 16 edges. The rail paths joined by two end rungs give a Hamilton cycle with 16. A one-lie bank forces degree at least three at all vertices, hence all 24 contacts. The full prism has no cut of size two or less: if both rail cycles are cut, each contributes at least two edges; if just one rail is cut, some rung also crosses; if neither is cut, any nontrivial cut crosses every rung. The order-16 cyclic generator chart C_16 has only degree two and cannot correct one lie with distinct contacts. Thus the same carrier size does not give the same fault tolerance.

## What the other two sources do, and do not, transfer

[Hexagon 2612.01866v1, Theorem 1.1](https://hexagonmath.org/pdf/2612.01866v1) states deterministic time 2^O(n) poly(bit length) for integer programming with n integer variables, including optimization. Applied to the [sparse integer-exception Gilbreath screen](https://github.com/eliottcassidy2000/math/commit/9d0735e17563c9fa1dcfa9f04db48b223bc0cd57), it gives the same bound with n replaced by the number k of named nonbinary cells: at most 2^(9k) cold-boundary/sign branches, dimension at most k after progression substitution, and polynomial-size explicit linear constraints. The factor for an explicitly supplied union of progression pieces remains. This is an **application of the stated preprint theorem**, not an independent verification of its full algorithm, and does not certify k on actual prime tapes.

[Big O Speedrun's reporting guide](https://bigospeedrun.com/about/) distinguishes claimed, independently reviewed, and formally verified results. Here the contact prices above have explicit cut lower bounds and path witnesses; the Gilbreath runtime invokes a stated theorem, and a replay of the screened predicate alone does not verify that runtime. In particular neither item improves the site's factoring or matrix-multiplication records.

The shared operation is to name the boundary data before eliminating it: generator contacts get parity cuts with a min-cost flow witness; signed integer gates get bounded lattice intersections. The torsion prism is an exact rational carrier, not a claim about Langlands or the infinite prime wall.

## Rational torsion replay
The transformation is y' = y + x/2. In the code a point houses (x,y'). Exact fractions are retained.
```js
const A=-15745932530829089880n;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const g=(b<0n?-1n:1n)*gcd(a,b);return [a/g,b/g]};
const plus=([a,b],[c,d])=>Q(a*d+b*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>plus(a,neg(b)),mul=([a,b],[c,d])=>Q(a*c,b*d),div=([a,b],[c,d])=>Q(a*d,b*c),zero=([a])=>a===0n,eq=(a,b)=>zero(sub(a,b));
const cv=(x,y)=>[Q(x),plus(Q(y),Q(x,2))];
function add(P,R){if(!P)return R;if(!R)return P;const [x,y]=P,[u,v]=R;let m;
if(eq(x,u)){if(zero(plus(y,v)))return null;m=div(plus(plus(mul(Q(3),mul(x,x)),mul(Q(1,2),x)),Q(A)),mul(Q(2),y));}
else m=div(sub(v,y),sub(u,x));
const s=sub(sub(sub(mul(m,m),Q(1,4)),x),u);
return [s,sub(mul(m,sub(x,s)),y)];}

const str=(P)=>P===null?"O":P.map(q=>q[0]+"/"+q[1]).join(",");

const S=cv(-4581539664n,2290769832n);
const T=cv(2132310660n,12167787556920n);
const V=[];let P=null;
for(let i=0;i<8;i++){V.push(P,add(P,S));P=add(P,T)}
if(P!==null||add(S,S)!==null||new Set(V.map(str)).size!==16)throw Error("wrong group");
if(new Set(V.map(P=>P?P[0].join("/"):"O")).size!==10)throw Error("wrong x fold");
```
