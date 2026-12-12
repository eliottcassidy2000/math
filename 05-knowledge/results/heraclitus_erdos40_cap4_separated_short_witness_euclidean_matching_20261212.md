# Erdős #40: exact packing of separated four-point short witnesses

[Ramanujan's midpoint split](./ramanujan_erdos40_short_sum_saturation_by_midpoint_parity_20261212.md) gives quadratically many short sums of multiplicity four under a global ordered cap of four. Here is an exact optimizer **among constructions using separated symmetric four-point blocks of diameter at most L**, where unordered block-pair sum ranges are disjoint. It is a tree matching, not a general upper bound for arbitrary sets with cap four.

Form the forest whose vertices are integer pairs (a,b), 1<=a<=b and a+b<=L. A vertex has children (a,a+b) and (b,a+b) if their coordinate sums are <=L; suppress a duplicate child. Then the maximum number M(L) of four-point blocks is the maximum matching size of this forest. In particular M(100)=1136, M(1000)=114592 and M(4000)=1835433. Each block produces one short sum with exactly four ordered representations.

## Why the Euclidean forest appears

A symmetric four-point shape is uniquely

    Q(a,b) = {0, a, a+b, 2a+b},    a,b>=1, 2a+b<=L,

with no imposed ordering on (a,b). Its four triples, modulo translations and reflections, have exactly the two gap signatures {a,b} and {a,a+b}. Reflection of a triple is available within Q itself because Q is symmetric. Two blocks can therefore overlap in at least three points under some translation if and only if they share one of these two signatures. Since one block is a translate of its own negative, the largest cross-block sum multiplicity (one order) equals the largest translate intersection. Thus the ordered cap of four is equivalent to no shared signature between any two blocks. A single block automatically meets the cap.

Treat each Q(a,b) as the edge from sorted(a,b) to (a,a+b). Each child (x,y) with x<y has unique parent sorted(x,y-x), by subtracting the smaller coordinate. Its sum strictly decreases; equal-coordinate vertices are roots. This proves both the forest and the matching criterion. For the forward implication, the cap bans any two edges meeting; for the reverse, translate the matched blocks to starts (2L+1)4^i, so different unordered block-pair sum ranges never meet. A single four-point block has just one sum of ordered multiplicity four: each of its elements must be paired under reflection about the same midpoint. In this construction different-block pairs cannot be short (their distance exceeds L).

## Recurrence and limiting density

Let f_L(a,b) be 1 if the vertex has an existing child with value 0, and 0 otherwise; compute from larger sums to smaller. Then M(L)=sum f_L. Indeed for each tree let its best matching when its root is left available be the sum of the unconstrained matching sizes of its child subtrees. Allowing the root to match one child improves this exactly by one if there is a child whose own unconstrained value exceeds its available-root value by zero. So f_L records that gain, and the gains telescope.

The recurrence also gives a well-defined leading constant. On the triangle D={0<x<=y, x+y<=1}, run the same recurrence with real x,y and threshold 1, and write f(x,y) for the resulting bit. Both children increase the coordinate sum by at least the original x, so the recursion is finite. Then

    M(L) = c L² + O(L^(5/3)),       c = integral_D f(x,y) dx dy.

For a direct proof, omit the width-ε strip x<ε at a normalized area and lattice cost O(ε+1/L). In the remainder every descendant admission test has boundary r x+s y=1 with nonnegative integers r,s=O(1/ε): for a parent inside the triangle the tested child has sum at most 2, and both initial coordinates are >=ε. Thus there are O(ε^(-2)) lines on which f can change. Each meets only O(L) grid boxes (including boxes touching a line). Errors from these boxes and the omitted strip are O(ε+1/(L ε²)) in the normalized Riemann sum. Take ε=L^(-1/3).

One simple rigorous bracket is 3/40 <= c <= 1/8. The upper bound counts half the vertices. For the lower bound a vertex with a leaf child always contributes. The regions 2x+y<=1<3x+y and x+2y<=1<x+3y each have area 1/24 inside D; their overlap has area 1/120. The computed finite ratios M(L)/L² are 0.114592, 0.114675 and 0.1147145625 at L=1000,2000,4000; these are not bounds on c. The graph reduction is exact for this separated-block class, not an optimality claim over more densely overlapping witnesses.

The gap-signature reduction is related to the short-difference partition in [Erdős–Turán's 1941 paper](https://www.renyi.hu/~p_erdos/1941-01.pdf), but here the witnesses consume two signatures at once. Archive prompts: [translation memory for difference families](./difference_family_operations_20261004.md) suggested remembering ordered triple gaps; [marked Artin–Schreier bottleneck matchings](https://github.com/eliottcassidy2000/math/commit/5edfbefcd30a34b74f2801ce4086b352956c963b) suggested pricing a combinatorial conflict before packing; [regular-polygon exact covers](https://github.com/eliottcassidy2000/math/commit/41d4f00a354370f10a9572df970aeeee8ae3285a) suggested passing from instances to a quotient of reused shapes. This does not settle Erdős #40.

```js

function matching(L) {
 const F=Array.from({length:Math.floor(L/2)+1},()=>new Uint8Array(L+1));
 let M=0;
 for(let s=L;s>=2;s--)for(let a=1;2*a<=s;a++){
  const b=s-a;
  const ok=(s+a<=L&&!F[a][s])||(s+b<=L&&!F[b][s]);
  if(ok){F[a][b]=1;M++}
 }
 return M;
}

const expected = [[3,1],[10,10],[25,69],[100,1136],[1000,114592],[2000,458700],[4000,1835433]];
for (const [L,n] of expected) if (matching(L)!==n) throw Error(L);
// Brute-force the shape conflicts at small L, independent of the forest.
for(let L=2;L<=10;L++){
 const W=[];
 for(let a=1;2*a<L;a++)for(let b=1;2*a+b<=L;b++)W.push([0,a,a+b,2*a+b]);
 const conflict=(X,Y)=>X.some(x=>Y.some(y=>X.filter(z=>Y.includes(z+y-x)).length>=3));
 const masks=W.map((A,i)=>W.reduce((m,B,j)=>m|((i===j||conflict(A,B))?1<<j:0),0));
 let best=0;
 function go(mask,n){
  if(!mask){best=Math.max(best,n);return;}
  const i=31-Math.clz32(mask&-mask);
  go(mask&~(1<<i),n);go(mask&~masks[i],n+1);
 }
 go((1<<W.length)-1,0);
 if(best!==matching(L))throw Error('conflict '+L);
}
```
