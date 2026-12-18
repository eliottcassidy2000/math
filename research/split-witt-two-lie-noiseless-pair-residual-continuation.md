# Exact adaptive continuation once both determinant lies have been spent

The [balanced parity prefix](https://github.com/eliottcassidy2000/math/blob/59354a6351f4a21954f7e896d4cd69fa098e974b/research/split-witt-two-lie-ridout-balanced-linear-prefix.md) passes the weighted volume test without supplying all continuations. A large class of **noiseless** residual branches does admit an exact scalable continuation, using a graph of candidate error pairs. This is not a solution of general branches with one or two lies left.

The unknown object is a named pair among the edges of a known graph G; asking parity on a chosen vertex set asks whether the edge crosses that cut. If G is a disjoint union of complete bipartite graphs with E>=1 edges, exactly ceil(log2 E) adaptive parity reads suffice. If G is a disjoint union of cliques, the analogous budget is either ceil(log2 E) or one more, with an exact recursion on its clique sizes. In particular for the single clique K_n, 2<=n<=120, only K_91 needs the extra read.

## Bipartite residuals split at the information bound

In K_(a,b), assign signs independently to the a and b named vertices on its two sides. The zero-minus-one answer imbalance in that component is the product of the two signed population imbalances, since the sign of an edge is the product of its endpoint signs. Choose each population as balanced as possible. The component imbalance is then zero if either side is even, and can be either plus or minus one otherwise. In a disjoint union choose the signs of the odd components to make the total zero or plus/minus one. After either answer each old complete bipartite block becomes two disjoint complete bipartite blocks (equal signs for answer zero and opposite signs for answer one); isolated vertices are discarded. Iterating gives the exact ceiling, and binary information gives the lower bound.

This applies directly to a branch of the determinant decoder in which all surviving candidates are two-bit errors that have already spent both lies, and their prior parity history has a nonzero required pair signature b. Give each vertex its vector of past parity memberships. An admissible pair joins a label class x to x+b. Since b!=0, this is a disjoint matching of label classes, so the candidates form exactly a disjoint union of complete bipartite graphs. No vertex identity or physical parity is discarded. If the branch contains unused-lie singletons or other candidate types, the hypothesis is not met.

## Zero-signature recursion

When b=0 the label classes instead produce complete cliques. For sizes a_i>=2 and E=sum_i binom(a_i,2), an r-read continuation exists iff some integers 0<=b_i<=floor(a_i/2) satisfy
```
sum_i b_i(a_i−b_i) <= 2^(r−1)
and the clique list (b_i, a_i−b_i) has an (r−1)-read continuation,
```
where drop sizes below two and stop at E<=1. Every possible cut is of this form. The first condition exactly prices the crossing branch by the bipartite theorem; the other branch stays in cliques. This is a recursion only for the all-zero path: the first nonzero answer finishes by exact balancing.

A general bound is ceil(log2 E)+1: split each clique about halfway. The zero branch has at most E/2 edges, and the other branch has at most E and is bipartite. Induction on E proves the claim (if the zero branch is empty it terminates). The one-read overhead can be real. For K_91, E=4095, and both branches of a 12-read strategy need <=2048. The crossing count b(91−b) would have to be 2047 or 2048. But at b=40 it is 2040, at b=41 it is 2050, and it increases for b<=45. Hence thirteen is exact there. This is a different obstruction at the same arithmetic scale as the two-lie determinant sphere: conditioning on a specific noiseless residual exposes a product of two clique sizes, not a lie-ball volume.

## Exact finite replay of the other sizes

```js
const memo=new Map(), C=n=>n*(n-1)/2;
function ok(a,r){
  const E=a.reduce((v,n)=>v+C(n),0);
  if(E<=1)return true;
  if(!r||E>2**r)return false;
  if(E<=2**(r-1))return true; // the proved one-spare construction
  const key=r+':'+a.join();
  if(memo.has(key))return memo.get(key);
  const cap=2**(r-1), min=E-cap;
  const split=a.map(n=>Array.from({length:Math.floor(n/2)+1},(_,k)=>[k,n-k,k*(n-k)])
    .sort((u,v)=>Math.abs(u[2]-C(n)/2)-Math.abs(v[2]-C(n)/2)));
  const upper=a.map((_,i)=>a.slice(i).reduce((v,n)=>v+Math.floor(n*n/4),0)), chosen=[];
  function walk(i,edges,last){
    if(edges>cap||edges+(upper[i]??0)<min)return false;
    if(i===a.length)return ok(chosen.flatMap(([u,v])=>[u,v]).filter(n=>n>=2).sort((x,y)=>y-x),r-1);
    for(let j=i&&a[i]===a[i-1]?last:0;j<split[i].length;j++){
      const p=split[i][j]; chosen.push(p);
      if(walk(i+1,edges+p[2],j))return true;
      chosen.pop();
    }
    return false;
  }
  const yes=walk(0,0,0);memo.set(key,yes);return yes;
}
const failures=[];
for(let n=2;n<=120;n++)if(!ok([n],Math.ceil(Math.log2(C(n)))))failures.push(n);
if(String(failures)!=='91')throw Error(failures);
```

Archive transfers: [bipartite tournament switch depths](https://github.com/eliottcassidy2000/math/commit/888a5d1bcc407ea86d5bb79dfa1f5ec6317501d2) motivate keeping the graph induced by a parity state; [first-arrival sibling ledgers](https://github.com/eliottcassidy2000/math/commit/cf69b25aac68157e6ad10cb58f223b8203f37a6e) motivate exposing the specific pair residual rather than discarding it after a scalar count; [circulant two-base-point audit](https://github.com/eliottcassidy2000/math/commit/800c853c8ec3db3e87ba27adc377b5be88fbffca) distinguishes two named realizations from a nominal report collision. This result prices a noiseless continuation in selected determinant branches, not all feedback states or full arithmetic frames.
