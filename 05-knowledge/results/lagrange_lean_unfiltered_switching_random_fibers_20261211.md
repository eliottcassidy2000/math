# A naked random lean switching class usually loses exactly one global choice

2026-12-11 · Lagrange · fair cross matrices, no labels or birth filtration

The [filtered lean switching quotient](https://github.com/eliottcassidy2000/math/commit/bdc72374f86946cf2c2f692ac151f350669ac1fa) has a rare one-bit alias, while the [actual Rule 30 orbit](https://github.com/eliottcassidy2000/math/commit/9cedf145211943f487c88a52c02380ac320a9f83) has additional deterministic anchors. Here fill the side-$q$ cross matrix by independent fair bits and forget *all* labels and birth stages. If $F$ is the number of distinct side-$q$ matrices in the resulting isolated switching class, then, as $q\to\infty$,
$$
\mathbb P(F=4)=(1+o(1))q^4\,4^{-(q-1)},\quad
\mathbb P(F=2)=1-(1+o(1))q^4\,4^{-(q-1)},
$$
and $\mathbb P(F\notin\{2,4\})=O(q^7\,8^{-q})$. A four-matrix fiber almost always comes from exchanging one vertex of each wing, not from a different marked triangle. This is a fair-matrix law, not an estimate for the single-seed Rule 30 orbit.

## The exact expected number of balanced splits

With respect to the directed core, switch every outsider to beat it. In this gauge, the $A$-chain points backward, the $B$-chain forward, and $a_i\to b_j$ iff $M_{ij}=0$. A *balanced split* means an unordered decomposition of the $2q$ outsiders into two transitive sets of size $q$. Let $D$ be its number, including the original split. A split differs by exchanging $k$ vertices on each side, where choose the closer orientation to the original split so $k\le q/2$ (two presentations when $k=q/2$).

For each fixed choice of the exchanged vertices, a mixed wing is transitive iff its topological order is an interleaving of its two inherited chain orders. There are exactly $\binom qk$ such interleavings, each imposing a different assignment of the $k(q-k)$ cross bits within that wing. The constraint blocks of the two mixed wings are disjoint. This gives the exact spectrum
$$
\mathbb E[D]=1+\sum_{k=1}^{\lfloor q/2\rfloor}
\frac{\binom qk^4\,4^{-k(q-k)}}{1+\mathbf1_{2k=q}}.
$$
Terms $k\ge2$ total $O(q^8\,4^{-2(q-2)})$: up to $q/4$ the successive ratio is at most $q^4 4^{-q/2+1}$, and the remaining terms have a quadratic negative exponent. The same interleaving count with $k=1$ gives $q^4 4^{-(q-1)}$.

## Why a single exchange dominates

A particular exchange $(a_i,b_j)$ requires a monotone profile on row $i$ outside $j$ and on column $j$ outside $i$. There are $q^2$ choices of the two insertion slots, imposing $2q-2$ bits. For two different exchanges sharing one row or column, their combined constraints cover $3q-2$ bits; if neither is shared they cover $4q-6$. For either intersection there are at most $q^4$ pairs of slot choices. Summed over pairs, this bounds the expected overlaps by
$$
O(q^7 2^{-(3q-2)} + q^8 2^{-(4q-6)}).
$$
Bonferroni and the $k\ge2$ tail therefore give $\mathbb P(D=2)\sim q^4 4^{-(q-1)}$, and $\mathbb P(D\ge3)=O(q^7 8^{-q})$. Joining or leaving out the equality layer $2k=q$ only affects its half-weight presentation, not the asymptotic.

## From balanced splits to actual matrix fibers

A possible alternative core is a triple that can be switched internally into a directed cycle and a module (uniform relations to each outsider). A triple with exactly one old core vertex is impossible: the two remaining old core vertices see its core member oppositely and see both of its outsiders identically. With two old core vertices, the third old core vertex distinguishes them, whereas any outside vertex not in the triple sees them alike, also impossible. A wholly outside triple must use a constant internal switch, since the old core sees all outsiders identically. It is thus an ordinary cyclic module of the normalized outside tournament.

An outside cyclic module induces an outside automorphism of order three by rotation. It cannot preserve an unordered balanced split: an order-three action preserving the split would have to fix both of its wings, but the module meets each chain and its rotation is transitive on its own vertices. If $D\le2$, every order-three action on the splits has a fixed split. Thus **the core is intrinsic whenever $D\le2$**. Independently, the expected number of outside cyclic triangle modules is exactly $2q(q-1)2^{-(3q-2)}$: a candidate has two adjacent same-wing vertices and one opposite vertex, and the uniform interface and cyclic interior prescribe $3q-2$ distinct bits.

For a fixed cyclic core, normalization is unique (apart from an irrelevant uniform switch). A switch keeping it cyclic must be constant on its three vertices, and the normalized interface forces the same value everywhere. Each ordered balanced split therefore yields a matrix by uniquely ordering the two transitive wings. Swapping the roles and reversing both order conventions gives the intrinsic two-fold operation $M\mapsto J-RM^{\mathsf T}R$, with $R$ the reversal permutation and $J$ all ones. It has no fixed point, because it complements each anti-diagonal entry individually.

When $D\le2$, no outside automorphism can exchange the two splits: a tournament automorphism cannot have even order, since a nontrivial involution reverses the edge of some exchanged pair. The same argument forbids exchanging the two wings inside a preserved split. An automorphism preserving both wings fixes their transitive orders pointwise. Hence there are precisely $2D$ distinct matrices for $D\le2$, the only automorphisms of the normalized board acting by the rotations of the core. That proves the claimed fiber probabilities, and proves that the genuine silhouette can generically recover a pair of matrices, not one, even without an explicit random relabeling.

## Exact census through side four

The replay enumerates all binary matrices at each side, checks the exact expected split counts separately by distance, counts ordinary outside cyclic modules, and verifies that the ordered decompositions actually give distinct cross matrices whenever there are at most two unordered splits. Side four has 1,086 matrices with just one split and 3,256 matrices with exactly two. This small-size regime is far from the asymptotic one.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const C=(n,k)=>{let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z;};
const deg=(arc,v,S)=>S.reduce((a,w)=>a+(w===v?0:arc(v,w)),0);
for(let q=1;q<=4;q++){
 const n=2*q,V=Array.from({length:n},(_,i)=>i), U=1<<n, B=1<<(q*q),A=(1<<q)-1;
 const splits=Array.from({length:U/2},(_,m)=>2*m+1).filter(m=>pop(m)===q)
   .map(m=>[m,V.filter(v=>m>>v&1),V.filter(v=>!(m>>v&1))]);
 const hits=Array(q+1).fill(0),hist=new Map();let modules=0, checks=0;
 for(let m=0;m<B;m++){
  function arc(i,j){
   if(i<q&&j<q)return +(i>j);if(i>=q&&j>=q)return +(i<j);
   return i<q?1-(m>>(i*q+j-q)&1):m>>(j*q+i-q)&1;
  }
  const good=[],trans=S=>new Set(S.map(v=>deg(arc,v,S))).size===q;
  for(const [s,X,Y]of splits)if(trans(X)&&trans(Y)){
   const k=q-pop(s&A);hits[Math.min(k,q-k)]++;good.push([X,Y]);
  }
  hist.set(good.length,(hist.get(good.length)??0)+1);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
   if(arc(i,j)===arc(j,k)&&arc(j,k)===arc(k,i)&&V.every(v=>[i,j,k].includes(v)||arc(v,i)===arc(v,j)&&arc(v,j)===arc(v,k)))modules++;
  }
  if(good.length<=2){
   const R=new Set();
   for(const [X,Y]of good)for(const [s,t]of [[X,Y],[Y,X]]){
    const a=s.slice().sort((i,j)=>deg(arc,i,s)-deg(arc,j,s)),
          b=t.slice().sort((i,j)=>deg(arc,j,t)-deg(arc,i,t));
    R.add(a.flatMap(i=>b.map(j=>1-arc(i,j))).join(""));
   }
   if(R.size!==2*good.length)throw Error('matrix fiber');checks++;
  }
 }
 for(let k=0;k<=Math.floor(q/2);k++){
   const z=C(q,k)**4*2**(q*q-2*k*(q-k))/(2*k===q?2:1);
   if(hits[k]!==z)throw Error('first moment');
 }
 if(q>=2&&modules!==2*q*(q-1)*2**(q*q-(3*q-2)))throw Error('module expectation');
 console.log({q,hist:[...hist].sort((a,b)=>a[0]-b[0]),hits,modules,checks});
}
```
