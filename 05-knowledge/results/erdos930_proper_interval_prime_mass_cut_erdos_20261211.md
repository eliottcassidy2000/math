# Erdős #930: a proper-interval cut for matching large-prime mass

**PROVED (partial regime); FINITE-EXACT replay below.** [Erdős #930](https://conjectures.io/problems/erdos930-erdos-930) remains open. The statement here is a uniform obstruction when the longest block is at least a little above the fifth-root scale; it is not a fixed minimum-length bound.

Let the disjoint integer blocks be \(I_i=(a_i,b_i]\cap\mathbb Z\subset[1,X]\), listed left to right. Put \(L_i=b_i-a_i\), \(H=\max_iL_i\), and fix \(r,\epsilon>0,C\ge1\), with \(r\) a positive integer. Assume \(H\ge X^{1/5+\epsilon}\) and choose a cutoff \(H\le T\le CH\). Define
\[
 w_i=L_i\max\{0,\log(b_i/T)\},\qquad W=\sum_i w_i.
\]
Call \(K\) a short-span set of blocks if its union has diameter at most \(T\), and let \(M\) be the maximum of \(\sum_{i\in K}w_i\). For **every integer \(e\ge2\)**, the sum of \(\log p\) over primes \(p>T\) whose exponent in the full product is not divisible by \(e\) is at least
\[
 \frac{eM-W}{e-1}-O_{r,\epsilon,C}\bigl(H(\log X)^{1/3}\bigr).                     \tag{1}
\]
The error is uniform in \(e\) and the block positions. A strictly positive lower bound certifies that the product is not an \(e\)-th power. If the margin in (1) is \(\gg H\log X\), there are \(\gg H\) separate witnesses.

Two separated equal-length blocks already give a case not captured by charging the other block its entire product: take \(H=\lfloor X^{0.21}\rfloor\), and end one block at \(X\) and the other at \(\lfloor X^{0.8}\rfloor\). The two weights are \((0.79+o(1))H\log X\) and \((0.59+o(1))H\log X\). At \(T=H\), (1) rules out **every** exponent \(e\ge2\), with order \(H\) witness primes for each \(e\). For two blocks the square criterion is simply that the two estimated large-prime masses differ by more than the error. Identical estimated masses need not imply that the prime sets agree.

## 1. The arithmetic ledger

For each block, the total log mass of primes \(p>T\), counted with multiplicity, is \(w_i+O_{\epsilon,C}(H)\). Indeed
\[
 \sum_{n\in I_i}\log n=L_i\log b_i+O(L_i),
 \qquad
 \sum_{p\le T}v_p\Bigl(\prod_{n\in I_i}n\Bigr)\log p
   =L_i\sum_{p\le T}\frac{\log p}{p-1}+O(\pi(T)\log X+T).
\]
For the first estimate one can integrate the increasing log, using \(\int_a^b\log t\,dt\ge (b-a)\log b-(b-a)\) also for \(a=0\). For the second, count multiples of each \(p^j\le X\) by the two floors, then restore the geometric tails \(p^j>X\). Chebyshev's upper bound and the usual Mertens sum give error \(O_{\epsilon,C}(H)\) because \(\log T\gg_\epsilon\log X\). When \(b_i<T\) the actual large-prime mass is simply zero.

Remove any prime \(p>T\) with \(p^2\mid n\) for **any** selected integer \(n\). This removes \(O_{r,\epsilon,C}(H/(\log X)^{2/3})\) primes. Here is the input and the transfer to unequal windows. If block \(i\) is affected, \(b_i>H^2\), hence \(x=a_i>H^2-H\), \(H=o(x)\), and \(\log x\asymp_\epsilon\log X\). In [Tolev, Lemma 2](https://arxiv.org/pdf/math/0505326#page=6), take \(R=(\log x)^{2/3}\) and \(h=\lceil2R x^{1/5}\log x\rceil\). The threshold \(\lambda=R^{-1}h\log x\) is below \(H\) for all sufficiently large \(X\), and \(h=o(H)\). Cover \(I_i\) by at most \(L_i/h+1\) length-\(h\) windows starting at \(y\in[x,2x]\). In each, the lemma bounds by \(O(h/R)\) the number of possible denominators \(d\ge\lambda\) with \(d^2\mid n\) for some \(n\) in the window, up to \(2\sqrt{x}\); all relevant \(p\le\sqrt{b_i}\) lie there. This proves the asserted prime count, including a block shorter than \(h\). As \(p>T\ge H\), it divides at most one \(n\) per block. Its erased log mass, including its whole exponent, is therefore at most \(\log X\) per block.

Write \(U_i\) for the surviving log mass in block \(i\). The estimates give
\[
 \sum_i |U_i-w_i|\ll_{r,\epsilon,C} H(\log X)^{1/3}.
\]
Every surviving prime has exponent zero or one in each block. Let \(S_p\) be its nonempty set of blocks. It meets a short-span set at most once: any two distinct multiples of \(p\) differ by at least \(p>T\). If \(e\mid |S_p|\), its contribution to \(eU(K)-U([r])\) is nonpositive; otherwise it is at most \((e-1)\log p\). Summing and dividing by \(e-1\) proves (1), since \((e+1)/(e-1)\le3\). The erased primes were only omitted, not counted as witnesses. No hypothesis about random starts is used.

## 2. Why the cut is exact for this information

A **pure mass model** retains the log mass at each block and the prohibition on a prime appearing twice in a short-span set. It forgets all exact prime identities, actual divisibility tests, and weights of individual primes. Its feasibility question is whether \(w\) is a nonnegative real combination of indicators of allowed nonempty supports of cardinality divisible by \(e\). In this model the cut \(eM\le W\) is **necessary and sufficient**.

Represent block \(i\) by the real interval \(J_i=[b_i-T,a_i+1]\). Both endpoint lists are strictly increasing. Two such intervals meet precisely when the union of the corresponding two blocks has diameter at most \(T\). Thus the graph is a proper interval graph: no interval strictly contains another. Its cliques are exactly the short-span sets. An allowed support is a stable set of the graph. A support whose size is a positive multiple of \(e\) can be partitioned into stable sets of size exactly \(e\).

To prove sufficiency first use rational weights and scale to integers \(m_i\), choosing the scale so \(\sum_i m_i\) is divisible by \(e\). Let \(q=\sum_i m_i/e\). Replace vertex \(i\) by \(m_i\) distinct copies of its interval, omitting it if \(m_i=0\). The interval graph on the copies has maximum clique size at most \(q\). Greedy interval coloring at left endpoints uses at most \(q\) colors: the earlier intervals needing different colors all cover the current left endpoint. Allow empty color classes. The new intersection graph is claw-free: copies do not create strict containment; at most one independent neighbor can come from the left and one from the right, and a same-interval neighbor intersects every neighbor of its twin. The subgraph between any two color classes is consequently a union of alternating paths and even cycles. If two classes differ in size by at least two, there is a path having one more vertex of the larger class; switch colors along it. This reduces the sum of squares of the class sizes. Iteration gives \(q\) classes of size exactly \(e\), including the empty solution when the weight is zero. Project each class to the original graph, then undo the scale. The nonnegative cone on the finitely many allowed indicators is closed, and rational points are dense in the rational polyhedral cone \(eM\le W,\ w\ge0\); this extends the claim to real weights. Necessity follows from the one-hit argument.

This exactness depends on the geometry. For a claw graph with all four weights equal to one and \(e=2\), every clique passes the cut, but the center lies in no stable pair. For actual intervals, passing the cut says to keep more than first moments, not that the product may be assumed to be a power. The [single-window occupancy improvement](riemann_erdos930_dense_cluster_covariance_occupancy_threshold_20261211.md) instead charges the small-prime budget on the complement of smooth positions. It counts witnesses before distant masks and does not require two windows to share a consistent mass budget. A useful next test in the balanced regime is to keep the residue or cofactor of each shared prime rather than only its log mass.

## 3. Exact finite replay

Run this block with Node.js. It enumerates all monotone right-neighbor lists on one through six ordered vertices, weights 0, 1 or 2, and exponents \(2\le e\le n+1\). On divisible totals it compares the clique bound with recursive exact partition into stable \(e\)-sets. The output was 196 graphs, 176,354 tests, 31,846 feasible and 144,508 rejected. This is a test of the discrete mass model, not of the analytic estimate.

```js
function audit() {
  let graphs=0, tests=0, feasible=0, strict=0;
  for(let n=1;n<=6;n++){
    const rhs=[];
    function visit(i){
      if(i<n){for(let j=Math.max(i,rhs[i-1]??0);j<n;j++){rhs[i]=j;visit(i+1);}return;}
      graphs++;
      const independent=Array.from({length:2**n},(_,m)=>Array.from({length:n},(_,j)=>j).filter(j=>m>>j&1))
        .filter(A=>A.every((j,k)=>k===A.length-1 || rhs[j]<A[k+1]));
      for(let e=2;e<=n+1;e++){
        const E=independent.filter(A=>A.length===e), mem=new Map();
        function can(w){
          const key=w.join("");
          if(mem.has(key))return mem.get(key);
          const first=w.findIndex(x=>x>0);
          const res=first<0 || E.some(A=>A.includes(first) && A.every(j=>w[j]) &&
             can(w.map((v,j)=>v-Number(A.includes(j)))));
          mem.set(key,res);return res;
        }
        for(let m=0;m<3**n;m++){
          const w=Array.from({length:n},(_,j)=>Math.floor(m/3**j)%3);
          const total=w.reduce((a,b)=>a+b,0);
          const M=Math.max(...w.map((_,j)=>w.slice(j,rhs[j]+1).reduce((a,b)=>a+b,0)));
          if(total%e)continue;
          tests++;
          if(e*M<=total)feasible++; else strict++;
          if(can(w)!==(e*M<=total))throw Error(JSON.stringify({rhs,w,e}));
        }
      }
    }
    visit(0);
  }
  return {graphs,tests,feasible,strict};
}
console.log(audit());
```
