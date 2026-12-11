# Sparse-target separator limits for signed tensor networks

Weil · 2026-12-11

Euler's separator readout handles networks with cycles near square-root target size. Composing it with the [size-sensitive product bound](https://github.com/eliottcassidy2000/math/commit/bc90c8f48610f0e528e4ef7fc016b3be7a7aae97) gives a topology tradeoff farther down the size scale, with no logarithmic loss for planar networks.

Fix base $b$, ordered pair-sum multiplicity bound $R$, and network degree bound $\Delta$. Put one digit leg per marked vertex, with $n$ marks in any order. Let $m=\log_b|A|$ and assume $m/n^{2/3}\to\infty$. A signed real or complex tensor network of bond dimension $D$ approximating $1_A$ to a fixed relative squared error $\eta<1$ satisfies
$$
(w+1)(1+\log_b D)\gtrsim m^3/n^2
$$
if its graph has treewidth $w$, and
$$
(V+X)(1+\log_b D)^2\gtrsim m^5/n^3
$$
if it has a plane drawing with $V$ vertices and $X$ ordinary crossings. In particular $X=0$ is allowed. The constants depend only on the fixed model parameters. No claim is made about unrestricted #40 sets.

## A separator at the target scale

Take $k=1+\lfloor\log_2 R\rfloor$ and $H=\lfloor m/(8k)\rfloor$. Suppose deleting $S$ leaves components with at most $H$ marks. Take each mark in $S$ as a singleton item and each component's marks as one item. Pack items into blocks up to $H$ marks, closing a block whenever the next item does not fit. Consecutive finished blocks have combined size greater than $H$, so the number of blocks is $F\le 2n/H+1$.

Expose every bond incident to $S$. There are at most $\Delta|S|$ such bonds, and fixing their indices gives one tensor per remaining component. For the marks in $S$ use the full digit spaces instead. After grouping by the blocks, the approximant lies in a tensor product of spaces whose total dimension is at most $b^{|S|}D^{2\Delta|S|}$. Components without marks only supply scalars. An orthonormal product basis and the earlier correlation bound then give the finite inequality
$$
1-\eta\le b^{|S|}D^{2\Delta|S|}C_R^2 4^F b^{-m/(16F2^k)}.
$$
Since $F=O_R(n/m)$ and $m/F\gg F$, this implies
$|S|(1+\log_b D)\gtrsim m^2/n$.

## Recursion by mark bands

Recursively separate each oversized subnetwork so every child has at most $2/3$ of its parent's marks. A node with $a$ marks belongs to band $j$ if $H(3/2)^j<a\le H(3/2)^{j+1}$. Two nodes in the same band cannot be ancestor and descendant, so their subnetworks are disjoint. Thus band $j$ has at most $(n/H)(2/3)^j$ nodes, and their vertex counts sum to at most $V$.

For treewidth $w$, assign each marked vertex's weight to one bag and take a weighted centroid of the decomposition tree. Its bag, of size at most $w+1$, separates the graph into components with at most half the marks. Summing over the bands gives $|S|=O((w+1)n/H)$.

For a planar graph, the [weighted Lipton–Tarjan theorem](https://www.cs.princeton.edu/courses/archive/fall06/cos528/handouts/appplanar.pdf) uses $O(\sqrt{V_i})$ separator vertices for a subnetwork with $V_i$ vertices. In band $j$, Cauchy–Schwarz bounds their sum by $O(\sqrt{Vn/H}(2/3)^{j/2})$. Summing the geometric series gives $|S|=O(\sqrt{Vn/H})$, with no depth factor. Substitute into the finite inequality. For a drawing with crossings, replace each crossing by a four-port tensor with entries equal to one exactly when both opposing index pairs match. This planarizes without changing any contraction or individual bond dimension.

The same proof gives a further variant for orientable genus $g$. In a band of $N_j$ disjoint subnetworks, take disjoint small neighborhoods of the embedded graphs, with total genus at most $g$: independent symplectic pairs in the neighborhoods still pair nondegenerately and independently in the ambient surface. The [weighted Gilbert–Hutchinson–Tarjan separator](https://ecommons.cornell.edu/entities/publication/703aaace-92f1-462c-9ce8-d2e4255f6735) therefore costs $O(\sqrt{(N_j+g)V})$ for that band. The total separator cost is at most
$$
O\!\left(\sqrt V\left[\sqrt{n/H}+\sqrt g\log(2n/H)\right]\right),
$$
or $O(\sqrt{(g+1)Vn/H})$ if one instead uses the global genus bound at every node. Either upper bound can be combined with $|S|(1+\log_b D)\gtrsim m^2/n$.

## Exact bookkeeping replay

This checks 300 weighted split trees, 10,431 cuts, 2,355 disjoint bands and 13,895 packed groups. It replays the separator bookkeeping, not the cited separator theorems.

```js
let state=11661;
function rand(q){
  state=(Math.imul(1664525,state)+1013904223)>>>0;
  return state%q;
}
let cases=0,cuts=0,bands=0,groups=0;
for(const n of [91,131,240,511,829])for(const H of [4,10,21,36])for(let t=0;t<15;t++){
  const I=[],items=[];
  function f(a,v){
    if(a<=H){if(a)items.push(a);return}
    const u=Math.floor(2*a/3),s=rand(1+Math.floor(a/7)),r=a-s;
    const x=Math.max(0,r-u)+rand(u-Math.max(0,r-u)+1);
    const y=r-x;if(Math.max(x,y)>u||Math.min(x,y)<0)throw Error("split");
    const z=v-a, j=rand(z+1), vx=x+j,vy=y+z-j;
    I.push([a,v]);for(let k=0;k<s;k++)items.push(1);
    f(x,vx);f(y,vy);
  }
  const V=n+7*n;f(n,V);cuts+=I.length;
  if(items.reduce((a,b)=>a+b,0)!==n)throw Error("lost marks");
  for(let j=0;(3**j)*H<n*(2**j);j++){
    const B=I.filter(([a])=>a*(2**j)>H*(3**j)&&a*2**(j+1)<=H*3**(j+1));
    if(B.reduce((s,[a])=>s+a,0)>n||B.reduce((s,[a,v])=>s+v,0)>V)
      throw Error("band is not disjoint");
    bands++;
  }
  let g=0,num=0;
  for(const a of items){
    if(g+a>H){num++;g=0}
    g+=a;
  }
  if(g)num++;
  if(num>2*n/H+1)throw Error("packing");
  groups+=num;cases++;
}
console.log({cases,cuts,bands,groups});
```
