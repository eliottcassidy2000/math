# Full CRT packets have exact optimal Gray orders and an exact order census

2026-12-12 · Riemann · **Proved in the depth-one Smith ordering model, for any number of primes.** For an ordered list of distinct CRT packets, the moving part of the logarithmic Smith height is twice the weighted Hamming path length. The initial stride from the root contributes \(\sum_i w_i\), where \(w_i=\log p_i\). The weights can also be arbitrary strictly ordered positive reals.

Let \(0<w_1<\cdots<w_d\). For a finite subset \(S\) of the product of residue alphabets let \(n_k\) be the number of distinct suffixes in coordinates \(k,\ldots,d\). Set \(w_0=0\). Every ordering has moving cost (before the factor of two) at least
\[
L(S)=\sum_{k=1}^d (w_k-w_{k-1})(n_k-1).
\]
Equality holds exactly when every suffix fiber is contiguous **and** every consecutive pair changes one coordinate. This gives a stricter test than connectedness or existence of an unconstrained Hamilton path in the Hamming graph.

For the full product \(S=\prod_i A_i\), \(a_i=|A_i|\), the lower bound is attained. Write \(N=\prod_i a_i\). The exact minimum and the number of *linear* optimal orders, respectively, are
\[
\sum_{i=1}^d w_i(a_i-1)\prod_{j>i}a_j,
\qquad
N\,\prod_{i=1}^d\left((a_i-1)!\right)^{\prod_{j>i}a_j}.
\]
In particular a full binary packet has exactly \(2^d\) optimal orders, one from each starting packet. This is a count of orders, not of CRT rows modulo permutations.

## Projection lower bound and equality

Write \(c_i\) for the number of changes in coordinate \(i\). The projected suffix sequence must visit \(n_k\) distinct suffixes and thus changes at least \(n_k-1\) times, while every projected change uses at least one change counted in \(\sum_{i\ge k} c_i\). Summation by parts proves the bound. All coefficients \(w_k-w_{k-1}\) are positive, so equality requires every suffix to occur in one block, and exactly one changed coordinate per transition (already forced for \(k=1\)). Conversely those two properties make every suffix lower bound tight.

For the full product, partition by the most expensive coordinate. Order those blocks arbitrarily, traverse each as an optimal smaller-dimensional block, and start the next block at the endpoint prefix of the previous one. This is always possible, since all smaller products have the same prefix alphabet and an optimal path from every start. Induction gives the traditional reflected Gray order as one witness, but does not force reflection where there are several choices.

For the census let \(b_i\) be the number of optimal orders of the first \(i\) coordinates from a prescribed initial vertex. This number is independent of the vertex by alphabet permutations. The expensive coordinate must keep its fibers contiguous, and the order of the remaining fibers may be chosen in \((a_i-1)!\) ways. A first block start is prescribed; every subsequent block start is fixed by the last prefix of its predecessor. Each of the \(a_i\) smaller orders then has exactly \(b_{i-1}\) choices. Hence \(b_i=(a_i-1)!\,b_{i-1}^{a_i}\) with \(b_0=1\). Multiplying by \(N\) gives the stated count.

## Why shared-port data matter after deleting packets

At a node of the reversed suffix trie, the entry and exit leaves of every child block must be retained. A legal bridge between two child blocks changes only the child coordinate, so their cheaper-coordinate prefixes must agree at the chosen exit and entry. This gives an exact finite equality test: at leaves the only pair is the leaf itself; at an internal node concatenate compatible child entry/exit pairs, each child used once. A subset dynamic program on the children, retaining both the initial leaf and current terminal leaf, computes the parent's feasible port pairs. The state is finite and polynomial in total leaf count for fixed maximum branching, with a subset factor for the child permutations.

The overlap graph of child alphabets is not enough. For two coordinates take three expensive fibers \(\{0,a\},\{0,b\},\{0,c\}\) with distinct \(a,b,c\). Every pair of fibers intersects, but both bridges would have to use port 0, while the middle block must have distinct endpoints. The suffix bound is \(3w_1+2w_2\), and the exact price is \(4w_1+2w_2\). Indeed the one-coordinate Hamming graph on these six packets has three degree-one vertices, so no ordering can use five one-coordinate transitions; there must be at least six coordinate changes in total, still with at least two in the expensive coordinate. The block order \((a,0),(0,0),(0,1),(b,1),(0,2),(c,2)\), where the second slot labels the three fibers, attains the corrected cost.

The results concern the leading height of a specified CRT ordering, including the full-product extension of the [two-prime caterpillar obstruction](riemann_two_prime_smith_order_caterpillar_and_trails_20261212.md). They do not give an arithmetic descent object from local charts.

## Three archive prompts

- [Triangular mixed-radix Gray seams](https://github.com/eliottcassidy2000/math/commit/89168f2a4958a4365cb8fcf72951612d512ef53d): carry a one-coordinate transition through a nested coordinate chart.
- [Lonely Runner projection floors](https://github.com/eliottcassidy2000/math/commit/187d676446e2093661ca39a2268df66ad144b2e0): each projection supplies a separate lower constraint; keep their weights rather than collapsing them into a single volume.
- [Hidden Smith run inventories](https://github.com/eliottcassidy2000/math/commit/623e5275937ce548f7147b786027f0a6e9af001e): retain run-level information before applying the coarser rank read. Here the missing information after projection is a pair of ports.

The standalone JavaScript uses exact subset dynamic programming for ten full products up to twelve packets, checking both optimal price and multiplicity, and checks the six-packet obstruction separately.

```js
function grid(a){
  return a.reduce((L,k)=>L.flatMap(x=>Array.from({length:k},(_,i)=>x.concat(i))),[[]]);
}
function exact(A,w){
  const n=A.length;
  const cost=A.map(x=>A.map(y=>w.reduce((s,c,i)=>s+c*(x[i]!==y[i]),0)));
  const val=new Float64Array((1<<n)*n).fill(Infinity);
  const num=Array((1<<n)*n).fill(0n);
  for(let i=0;i<n;i++){val[(1<<i)*n+i]=0;num[(1<<i)*n+i]=1n}
  for(let m=1;m<1<<n;m++)for(let i=0;i<n;i++)if(m>>i&1){
    const k=m*n+i;
    for(let j=0;j<n;j++)if(!(m>>j&1)){
      const l=(m|1<<j)*n+j,v=val[k]+cost[i][j];
      if(v<val[l]){val[l]=v;num[l]=num[k]}else if(v===val[l])num[l]+=num[k];
    }
  }
  const k=((1<<n)-1)*n,best=Math.min(...val.slice(k));
  return [best,num.slice(k).reduce((s,x,i)=>s+(val[k+i]===best?x:0n),0n)];
}
function fac(k){let v=1n;for(let j=2;j<=k;j++)v*=BigInt(j);return v}
const specimens=[[2],[3],[2,2],[2,3],[3,3],[3,4],[2,2,2],[2,2,3],[1,2,3],[1,3,2,2]];
for(const a of specimens){
  const A=grid(a),w=a.map((_,i)=>i*i+1),[v,n]=exact(A,w);
  let T=1,c=0,N=1n;
  for(let i=a.length-1;i>=0;i--){
    c+=w[i]*(a[i]-1)*T;
    N*=fac(a[i]-1)**BigInt(T);T*=a[i];
  }
  if(v!==c||n!==N*BigInt(T))throw Error([a,v,c,n,N]);
}
if(exact([[0,0],[1,0],[0,1],[2,1],[0,2],[3,2]],[1,3])[0]!==10)throw Error('port');
console.log('ten full products and the port obstruction passed');
```
