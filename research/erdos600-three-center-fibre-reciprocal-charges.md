# Three-center triangle fibres: two reciprocal edge charges

[The thin fibre factorization](https://github.com/eliottcassidy2000/math/blob/7ac3115b6c85b0f09737ebe43566a362321d5c81/research/ramanujan_erdos600_thin_triangle_fibre_product_20261213.md) asks for the first thick chart. Let M(a,b,c) be the maximum size of a simple tripartite graph on shores A,B,C of those sizes where every edge belongs to one or two triangles. For b≤c set U(b,c)=min(6b+2c,9b+c,15b). Then

* U−120 ≤ M(3,b,c) ≤ U, with a constant independent of b,c.
* If b≥2 and c≥3b, M(3,b,c)=U exactly.
* M(3,b,b)=8b if and only if 3 divides b and b≥6 (positive b). Equality forces the three two-element A-neighborhood types, equally many in each shore, and every unequal-type cross block is 2-regular. This also characterizes all equality graphs at b=c.

These are chart results, not estimates on the density or optimal fibre allocations of unrestricted Erdős #600 hosts.

## Charges that work at every center size

Let S=N_A(u), T=N_A(v) at a BC edge uv, with s=|S|, t=|T| and x=|S∩T|∈{1,2}. Give each vertex its incident A-edges as base charge. At a u∈B, sum x over cross neighbors is at most 2s; at v∈C it is at least t. Moreover t≤x+a−s. Three independent budgets give:

1. Split a BC edge into t/2 on B and 1−t/2 on C. The B charge at u is at most s+(a−s+1)s=(a+2−s)s, by t≤(a−s+1)x. C charge is at most 2: t=0 is isolated in BC; t=1 has at most two neighbors; t=2 is immediate; t≥3 needs at least ceil(t/2) neighbors, giving charge at most t−(t−2)ceil(t/2)/2≤2. This gives floor((a+2)^2/4)b+2c.
2. Split it into (t+x)/2 on B and 1−(t+x)/2 on C. The B charge is at most s+(a−s+2)s=(a+3−s)s. For C it is at most 1: t=0,1 give 0,1 directly. For t≥2 we need (t−2)d+sum x≥2(t−1), where d is the cross degree. If t=2 this follows from sum x≥2; if t≥3 use d≥2 and sum x≥t. This gives floor((a+3)^2/4)b+c.
3. At most ab edges are AB; at most 2ab triangles use them. Every AC and BC edge is covered, so each of those two shores of edges has size at most 2ab. Total ≤5ab.

Negative bookkeeping weights on C are allowed: charges sum to the literal edge count. The difference between the first two bounds is that the second retains the actual intersection size, not just the neighbor's full A-type.

## Constructions and rigidity

At b=c=3m with m≥2, put m vertices of each two-subset type on each shore. Between every unequal pair of types put a 2-regular bipartite graph, using offsets 0 and 1 in cyclic order. Equal types do not interact. Each BC edge has one page; each A-spoke has two. The score is 8b.

Conversely, if b=c and score is 8b, the first charge is tight in both orientations. All vertices on both shores have size two or three (only those reach B charge six). A size-three vertex cannot meet another size-three vertex (their intersection would be three), or a size-two vertex: that size-two vertex would fail equality in t≤2x, because its neighbor has t=3 and x=2. So every type has size two. Equality now requires distinct types at each cross edge and sum x=4 at every vertex. The two center coordinates must each appear exactly twice, so each of the two other types is met twice. Consequently type counts B_i=C_j whenever i≠j (including empty blocks), forcing all six counts equal. Simplicity requires this common positive count to be at least two.

For c=3b and b≥2, every vertex on B has all three A-neighbors. For each a∈A use b distinct C-vertices with sole A-neighbor a, attached to cyclic consecutive pairs in B. Every AB spoke has two pages. Splitting one such C-vertex of cross degree two into two singleton neighbors adds exactly one edge (one more AC edge) and preserves all legality; repeat to c=6b, then pad with isolates. This attains the other two lines.

For b≤c≤3b, combine balanced (6,6) and full-center (6,18) blocks, using the same three centers but no cross edges between blocks. Take floor((3b−c)/12) of the former and floor((c−b)/12) of the latter. The leftover B count is less than 12; the leftover C count less than 24. Ignore these vertices and lose less than 120 from the common score line 6b+2c. Each center-spoke belongs to just one block.

## Atlas cross-check

The [orphan edge ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/replacement-stars-orphan-page-capacity.md) separates a physical edge from its page usages: the two charges here never count the same edge twice. The [thin fibre atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/unique-page-fibre-factorization-and-thin-capacity.md) says the allocation is shared across charts even when contacts factor. The [grid helper budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/grid-shield-addresses-and-hidden-page-helpers.md) illustrates why intersection capacity cannot be read from the size of the mark alphabet alone. Here the exact balanced construction deliberately forbids equal types at a cross edge even though they would pass its individual page test.

## Replay

```js

const pop=x=>(x&1)+((x>>1)&1)+((x>>2)&1);
function verify(b,c,S,T,links,target){
 const p=S.map(()=>[0,0,0]),q=T.map(()=>[0,0,0]),seen=new Set;
 for(const [i,j] of links){
  const key=i*c+j, x=S[i]&T[j];
  if(seen.has(key)||pop(x)<1||pop(x)>2)throw Error("cross page");
  seen.add(key);
  for(let k=0;k<3;k++)if(x>>k&1){p[i][k]++;q[j][k]++;}
 }
 for(const [types,deg] of [[S,p],[T,q]])for(let i=0;i<types.length;i++)
  for(let k=0;k<3;k++)if((types[i]>>k&1)?deg[i][k]<1||deg[i][k]>2:deg[i][k]!==0)throw Error("center page");
 if([...S,...T].reduce((v,x)=>v+pop(x),0)+links.length!==target)throw Error("score");
}
for(let m=2;m<=50;m++){
 const b=3*m,S=Array.from({length:b},(_,i)=>7^(1<<Math.floor(i/m))), L=[];
 for(let g=0;g<3;g++)for(let h=0;h<3;h++)if(g!==h)for(let i=0;i<m;i++)
  for(const d of [0,1])L.push([g*m+i,h*m+(i+d)%m]);
 verify(b,b,S,S,L,8*b);
}
for(let b=2;b<=24;b++)for(let c=3*b;c<=7*b;c++){
 const T=[], L=[], S=Array(b).fill(7); let splits=Math.min(c-3*b,3*b);
 for(let a=0;a<3;a++)for(let i=0;i<b;i++){
  L.push([i,T.length]); if(splits){T.push(1<<a);splits--;}
  L.push([(i+1)%b,T.length]); T.push(1<<a);
 }
 while(T.length<c)T.push(0);
 verify(b,c,S,T,L,Math.min(9*b+c,15*b));
}
```
