# The up–down metric distinguishes tournament types from rooted perspectives

Eliott's early counts are vertex perspectives: the two order-three tournaments contribute $3+1=4$ vertex orbits, and the four order-four tournaments contribute $4+4+2+2=12$. At order five the rooted count is 48 but [A000568](https://oeis.org/A000568) gives 56 unrooted order-six types. The old [guarded Hall extension](https://github.com/eliottcassidy2000/math/commit/272a409d3e599a7f4d25e367e6279336b6b523b1) and the [rooted extension discussion](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-260-rooted-tournament-layer-decomposition.md) motivate a local inverse question: **what exactly does the unit sphere on either side of an individual tournament measure?**

Use $p\ge2$ arrow states and a palette involution $\iota$ for reading an arc from the opposite end; write $f$ for the number of fixed states. For example on $\mathbb Z/p\mathbb Z$, $x\mapsto1-x$ gives ordinary tournaments at $p=2$ and one neutral state at odd $p$. A labeled complete pair chart assigns independently one state to every unordered pair, read from the other end by $\iota$. Quotient by relabeling. In the edit metric, insert or delete a vertex, or change one pair-state, at cost one, and use shortest-path distance. The next-size and previous-size radius-one shells are exactly the distinct unrooted extensions and the distinct unrooted deletion cards. More generally distance equals the absolute size difference iff the smaller type occurs as an induced subchart of the larger, because a shortest path of that length can use only moves of the same size sign.

## Exact generic fan theorem

Call a chart card-simple when each one-vertex deletion is rigid and all its deletion types are different. If $T$ is card-simple on $n$ vertices, its lower and upper unit-sphere counts are exactly
$$
  d_{\downarrow}(T)=n,\qquad
  d_{\uparrow}(T)=p^n-\frac{n(p-f)}2.
$$
Its **rooted** extension count is $p^n$. A uniformly random labeled $p$-state chart is card-simple with probability $1-e^{-\Omega_p(n)}$ for fixed $p$, so this is the typical exact fan, including its linear defect. At $p=2$, the typical two shells are $n$ and $2^n-n$, not a perspective count for the whole next size.

Every attachment word $a:V(T)\to[p]$, read from the arriving vertex, gives a rooted extension. For any $T$ the rooted count is $|\operatorname{Aut}T|^{-1}\sum_{g\in\operatorname{Aut}T} p^{c(g)}$, since a fixed word is constant on the vertex cycles. Card-simplicity implies rigidity of $T$, since an automorphism moving a vertex would equate two cards and an automorphism fixing one would restrict to the identity on its card.

Suppose two attachment words give the same unrooted child. An isomorphism fixing the arriving vertex is trivial. Otherwise let it send the arriving vertex to an old label $v$, with old label $u$ sent to the arriving vertex. It identifies $T-u$ with $T-v$, so $u=v$, and it fixes their common remaining card pointwise. Thus it swaps only the new vertex and $u$. This is possible precisely when the new vertex copies $u$'s comparisons to all other old vertices. On that one $p$-word pocket the swap sends the free $u$-comparison to its involute. Different pockets cannot overlap: old vertices with identical comparisons to every third vertex would already have isomorphic deletion cards. Thus each pocket replaces $p$ marked words by $(p+f)/2$ unmarked classes and there are exactly $n$ pockets. This proves the formula and classifies all losses: no longer permutation can cause a typical collision.

## Why the card condition is overwhelmingly likely

An isomorphism between two cards (or a nontrivial automorphism of one card) extends to a nonidentity permutation $\sigma$ on the original labels, sending the omitted vertex of its domain to the omitted vertex of its range. Fix $\sigma$ with support size $k$ and one omitted label. For $k\le n/2$, each fixed vertex other than the possible omitted one forces the colors to moved vertices, read consistently toward it, to be constant on each nontrivial permutation cycle of moved vertices. Removing the comparison out of the one omitted label does not disconnect the equality chain around that cycle. This costs at least $p^{-k/2}$ per fixed vertex, on disjoint pair variables. There are at most $n^k$ permutations of support $k$.

For $k>n/2$, at least $k(n-k/2-1)\ge n^2/4-O(n)$ unordered pairs move: the only fixed pairs touching moved vertices can be transposition pairs. On a full moved pair-orbit of length $a\ge2$, an isomorphism gives equality constraints up to $\iota$ of rank at least $a-1$, in the sense that there are at most $p$ free choices. Removing all equations on pairs meeting the omitted vertex loses at most $n-1$ of these independent constraints. Thus the probability for any such witness is $p^{-\Omega(n^2)}$, even after summing over $n!$ permutations and $n$ choices of omission. The two ranges give the exponential exceptional bound.

The same conclusion holds for the **converse-merged** metric when converse applies $\iota$ to every pair. For nontrivial $\iota$, the extra failure event is a card isomorphic to the converse of a card (allowing the same card). In the small-support range, comparisons between fixed vertices in the nonomitted card must themselves be fixed states. There are $\Omega(n^2)$ of these and $f/p<1$; in the large-support range the same moved-pair bound works because replacing any prescribed relation by its involute still allows at most one free state per equality component. Thus no new typical collisions arise. If $\iota$ is the identity the extra quotient does nothing.

## A local metric is not a global enumerator

Let $m(U,T)$ be the number of vertices of child $U$ whose deletion gives $T$, and let $a_T,a_U$ be the automorphism orders. The number of labeled attachment words on fixed $T$ giving $U$ is exactly $m(U,T)a_T/a_U$: count labelings that send the new vertex to each one of those places, then divide by the automorphism order of $U$. This is the incidence datum the raw metric drops. It gives an exact mass-transport law: uniform labels, followed by random attachment going up or uniform vertex deletion going down, produce the same joint distribution. In particular the automorphism-weighted size-$n$ mass is $p^{\binom n2}/n!$ for labeled charts modulo relabeling. To recover global **unweighted** class counts one must keep more than the cardinality of a sphere about a single chart. For the size-changing dictionary, the useful mark is the actual deleted vertex or its incidence multiplicity, not just the distance.

This is a discrete correspondence with an exact up/down transport identity, not a construction of an absolute shtuka. The replay checks the exact fan for one ordinary chart and two larger palettes, retaining all attachment words and counting their unrooted collisions.

```js
const range=n=>Array.from({length:n},(_,i)=>i);
function perms(xs){
 return xs.length?xs.flatMap((v,i)=>perms(xs.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]];
}
const modp=(x,p)=>(x%p+p)%p;
function matrix(n,p,mask){
 const C=Array.from({length:n},()=>Array(n).fill(0));
 for(let j=1;j<n;j++)for(let i=0;i<j;i++){
    const x=mask%p;mask=(mask-x)/p;C[i][j]=x;C[j][i]=modp(1-x,p);
 }
 return C;
}
function key(C,p,ps,keep=range(C.length)){
 let best=Infinity,att=0;
 for(const pi of ps){
   let a=0,h=1;
   for(let j=1;j<pi.length;j++)for(let i=0;i<j;i++){
     a+=h*C[keep[pi[i]]][keep[pi[j]]];h*=p;
   }
   if(a<best){best=a;att=1}else if(a===best)att++;
 }
 return [best,att];
}
let seed=0x23515fea;
function rnd(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
const fixtures=[];
for(const [n,p] of [[7,2],[5,3],[5,4]]){
  const deck=perms(range(n-1)),full=perms(range(n+1));
  let C,id,E;for(let count=0;count<500;count++){
    id=rnd()%p**(n*(n-1)/2);C=matrix(n,p,id);
    E=range(n).map(v=>key(C,p,deck,range(n).filter(i=>i!==v)));
    if(E.every(a=>a[1]===1)&&new Set(E.map(a=>a[0])).size===n)break;
    C=null;
  }
  if(!C)throw Error("fixture");
  const children=new Set();
  for(let word=0;word<p**n;word++){
    const D=C.map(row=>row.slice());D.push([]);let b=word;
    for(let i=0;i<n;i++){const v=b%p;b=(b-v)/p;D[i].push(v);D[n].push(modp(1-v,p))}
    children.add(key(D,p,full)[0]);
  }
  const f=p%2;
  if(children.size!==p**n-n*(p-f)/2)throw Error("fan");
  fixtures.push({p,n,id,cards:E.map(a=>a[0]),children:children.size});
}
console.log(fixtures);
```
