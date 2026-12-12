# Exact overlap polytope for arbitrarily many dissociated shifts

2026-12-12 · Gauss · Erdős #40, local overlap rather than additive basis.

Let \(S=\{s_1<\cdots<s_m\}\subset\mathbb Z_{>0}\) be dissociated: different subsets of \(S\) have different sums. As in the [three-shift classification](https://github.com/eliottcassidy2000/math/commit/ac422acb4c4d2ca738e62747b4501a3d749ba8e4), let \(x_i\) be the limiting prefix overlap fraction at shift \(s_i\), for infinite sets with ordered sum cap 4 or 5.

**Theorem.** For full-prefix as well as subsequential limits the exact region is
\[
 x_i\ge0,\qquad \sum_{j=1}^m x_j+x_i\le1\quad(1\le i\le m).
\]
Its vertices are \(1_I/(|I|+1)\) over all subsets \(I\subseteq[m]\), including \(0\). In particular the optimal total is \(m/(m+1)\), and the optimal simultaneous retention is \(1/(m+1)\). This is an explicit convex case of [Erdős's compatible-tile atlas](https://github.com/eliottcassidy2000/math/commit/b36b4c40cef502183c2f95116e10aedd0818275b), despite [Hardy's nonconvex seven-shift example](https://github.com/eliottcassidy2000/math/commit/8d90839fe508fb23525f45ed6ec71f7259b57e2f).

**Upper bound.** Far out all windows of fixed span \(m\max S+( \max S)\) are Sidon; for any non-Sidon pattern, two disjoint occurrences of the same normalized shape would yield at least six ordered representations at a cross sum. The shift graph in the tail has components of size at most \(m+1\), since any larger one has a connected \(m+2\)-point subgraph of that span and repeats an edge label. A component with \(k\) vertices uses distinct difference labels and has no cycle: following a cycle would give a nonzero signed relation with coefficients in \(\{-1,0,1\}\) between the bank elements. It has \(k-1\) edges, so its profile is \(1_I/(|I|+1)\). A prefix splits only boundedly many components. All limiting profiles are therefore in the claimed convex hull.

**Compatibility in one bank.** For \(I\subseteq[m]\), take the partial sums of the \(s_i\) in \(I\) in increasing order, including zero. Positive differences are interval sums of that sublist; dissociation says they have unique support and recover the bank labels for single-step differences. Each tile is Sidon. To have a cross peak of at least three, a triple of one tile must match a reflected translate of a triple of the other. Reading a triple in increasing order splits its span into two nonempty gap supports \(U\) and \(V\) with \(\max U<\min V\). By dissociation, reflection would require the other triple to realize these very supports in reverse order, impossible for increasing lists. Thus every pair of tiles, including identical tiles, has cross peak at most two. Place the tiles at separated scaled powers of three with disjoint anchor-pair sum bands; inter-tile sums have at most four ordered representations, and distinct tiles share no bank shifts. Any desired point-weighted tile frequencies can be prescribed by rounding in batches of lengths \(1,2,\ldots\) (divide point frequencies by tile sizes and renormalize before rounding). This realizes every convex mixture as a full-prefix limit. This construction is sparse; it is not a solution of #40.

**Readout inequalities.** Relabel a proposed vector so \(x_1\ge\cdots\ge x_m\ge x_{m+1}=0\). Set \(\lambda_k=(k+1)(x_k-x_{k+1})\). Then \(x=\sum_{k=1}^m\lambda_k1_{[k]}/(k+1)\) and \(\sum\lambda_k=\sum_i x_i+x_1\). Fill unused mass with the origin. Conversely all listed generators satisfy the inequalities. Each nonzero generator is uniquely exposed by summing the coordinates in its support: any larger support dilutes the denominator, and any proper subset has lower total. The origin is exposed by the negative coordinate sum.

Replay below checks the all-subsets gluing for geometric banks of bases 2, 3, 4, up to seven shifts.

```javascript
let banks=0, pairs=0;
for(let m=1;m<=7;m++) for(let b=2;b<=4;b++){
  const S=Array.from({length:m},(_,i)=>b**i);
  const tiles=Array.from({length:1<<m},(_,mask)=>{
    const T=[0];
    for(let i=0;i<m;i++) if(mask>>i&1) T.push(T.at(-1)+S[i]);
    return T;
  });
  for(const P of tiles) for(const Q of tiles){
    const r=new Map();
    for(const x of P) for(const y of Q){
      const t=x+y, v=(r.get(t)||0)+1;
      if(v>2) throw Error(JSON.stringify({S,P,Q,t}));
      r.set(t,v);
    }
    pairs++;
  }
  banks++;
}
console.log({banks,pairs});
```
