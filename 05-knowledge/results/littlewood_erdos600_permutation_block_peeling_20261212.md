# Two compatible escape locations in permutation covers

This extends the packing part of the [two-matching ternary argument](https://github.com/eliottcassidy2000/math/blob/356393f9f9665123b7782115c7ea7b18eabb7a4c/05-knowledge/results/littlewood_erdos600_two_compatible_ternary_insertions_20261212.md) to arbitrary triangle-preserving permutation covers of the same 81-point affine-polar base. If any lifted pair over a base gap has exactly one or two old common neighbors, then two compatible base gaps admit simultaneous insertions. For a regular cover the insertions are full matchings, giving **2N/81** additional edges at book cap two. For a nonregular cover the theorem guarantees **four edges**, two over each of the base gaps, but not necessarily two full matchings. The regular case was obtained independently via the [group ring](https://github.com/eliottcassidy2000/math/blob/df1a815c517c35ccdd9aa35ed52e55f3af16d973/research/erdos600_two_compatible_insertions_for_every_regular_deck_20261212.md). This is a conditional packing statement, not unrestricted escape or a solution of [Erdős #600](https://www.erdosproblems.com/600).

## Square defect as a matrix of linear maps

Let \(X=\mathbb F_3^4\) with \(Q(a,b,c,d)=ab+c^2+d^2\), and put an old edge between points at nonzero singular difference. Each vertex has 20 neighbors, an old edge has one common neighbor, and a gap has six. A cover assigns a fiber of size \(m\) to each base vertex and a matching to each old edge, with inverse matching on reversal. Triangle preservation says the composition around each base triangle is the identity.

Work over \(\mathbb F_3\) and let \(T\) be lifted adjacency plus identity, in \(81\times81\) blocks of size \(m\). It has identity diagonal and invertible permutation blocks on old edges. Let \(B=T^2\). On the diagonal, the block is \(21I=0\); on an old edge, its unique two-step route agrees with the old matching, so the block is three times that matching and vanishes. On a gap \(xy\), \(B_{xy}\) is the sum of its six route permutation matrices. In each row the positive integer route counts partition six. They are all multiples of three precisely when there is no count 1 or 2: a count 4 or 5 would leave a remainder of 2 or 1. Thus a block is nonzero exactly when the gap is eligible at at least one lifted point. In particular, the condition is exact for permutation covers, not just for scalar signings. Also \(B_{yx}=B_{xy}^{\mathsf T}\) and \(TB=BT\) by construction.

## A four-round support certificate, independent of all matchings

Two base gaps are compatible if their endpoints are disjoint and their four cross pairs do not contain three old edges. Three cross edges are precisely the possible pattern that adds a page to the same old edge from both proposed insertions. If an eligible anchor has no compatible eligible gap, the support of \(B\) is inside the 290 gaps incompatible with it (including the anchor).

In a block commutation equation at \((x,y)\) the diagonal terms cancel. Each surviving term is one possible gap block (or its transpose) multiplied by an invertible permutation block; a gap variable cannot occur twice at one off-diagonal equation since its endpoints would have to include both \(x\) and \(y\), and diagonal contributions were excluded. If just one candidate remains, it must vanish. For each anchor norm the four simultaneous rounds remove **98, 88, 60, 44** candidates. The support is therefore empty, a contradiction. Translations and norm-preserving linear maps reduce to the two displayed axes: for equal-norm \(u,v\), reflection in \(u-v\) takes \(u\) to \(v\) if nonsingular, otherwise reflection in \(u+v\) followed by negation does. One of these reflecting vectors is nonsingular, since the two norms sum to \(4Q(u)\ne0\).

The argument only uses invertibility on old edges, and works with any field or square block size for a gap-supported transpose-symmetric or transpose-skew commuting matrix. In particular this is shorter than the four scalar rank certificates in the earlier result. If a cover is regular, left deck multiplication acts freely and transitively on each fiber. Choose one eligible lifted pair over each of the two base gaps; taking each deck orbit gives a full matching whose edges all have at most two witnesses. For arbitrary covers, the eligible pairs over a single gap form a bipartite graph containing a matching of size at least two. Otherwise its nonempty edge set is a star, so all eligible entries of the route-count matrix lie in one row or one column. If in one row, the others have counts all divisible by three and the column sums are all six, forcing that row also to have counts divisible by three. The column case is the transpose. Take two disjoint edges over each gap. The two matchings use disjoint endpoint fibers from one another; no triangle uses two additions, and compatibility ensures no old edge receives two added pages.

The barrier is now sharply separated: we need to rule out \(T^2=0\), not find compatible pairs after escaping it. For example, the [translation-hyperplane double-cover result](https://github.com/eliottcassidy2000/each-problem/blob/ce7a57fd1fae13ff62646ca6382a47ad8a0d5b82/erdos-600/binary-cover-translation-hyperplane-escape.md) is a stronger packing guarantee in its restricted class; it does not establish unrestricted double-cover escape.

## Replay

```js
const peel = (type)=>{
const mod=x=>(x%3+3)%3, V=Array.from({length:81},(_,i)=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3)), Q=([a,b,c,d])=>mod(a*b+c*c+d*d), D=(i,j)=>Q(V[i].map((x,z)=>x-V[j][z])), G=V.map((_,i)=>V.map((_,j)=>i!==j&&D(i,j)===0)), pairs=V.flatMap((_,i)=>V.map((_,j)=>[i,j]).filter(([i,j])=>i<j&&!G[i][j]));const anchor=pairs.find(([x,y])=>x===0&&D(x,y)===type);
function compat(e,f){if(new Set([...e,...f]).size<4)return false;for(let a=0;a<2;a++)for(let b=0;b<2;b++)if(G[e[a]][f[b]]&&G[e[1-a]][f[b]]&&G[e[a]][f[1-b]])return false;return true}
const cand=pairs.filter(p=>!compat(anchor,p));const H=V.map(()=>new Map());for(let i=0;i<cand.length;i++){let [a,b]=cand[i];H[a].set(b,i);H[b].set(a,i);}
const nn=V.map((_,i)=>V.map((_,j)=>j).filter(j=>G[i][j]));
let rows=[];for(let x=0;x<81;x++)for(let y=x+1;y<81;y++) {const r=[];for(const n of nn[x])if(H[n].has(y))r.push(H[n].get(y));for(const n of nn[y])if(H[n].has(x))r.push(H[n].get(x));if(r.length)rows.push(r);}
const todo=new Set(cand.keys()), rounds=[];while(true){const singles=new Set();for(const row of rows){const r=row.filter(j=>todo.has(j));if(r.length===1)singles.add(r[0]);}if(!singles.size)break;rounds.push(singles.size);for(const j of singles)todo.delete(j);}
return {anchor,n:cand.length,rounds,left:todo.size};
};
for (const q of [1, 2]) {
  const r = peel(q);
  console.log(r);
  if (r.n !== 290 || r.left !== 0 || r.rounds.join() !== "98,88,60,44")
    throw Error("support certificate failed");
}
```
