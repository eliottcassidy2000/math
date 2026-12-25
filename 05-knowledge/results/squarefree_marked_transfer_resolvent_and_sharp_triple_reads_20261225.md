# Marked Hamilton transfer: squarefree resolvent, exact endpoint error, and sharp triple-read budget

## Sources and scope
March [Opus S24](https://github.com/eliottcassidy2000/math/commit/63f7aef8077128ae4b105cf6635eaac127360f99) computed the signed split M and asked for an explanation of the per-endpoint error whose sum vanishes. [Transfer 385](https://github.com/eliottcassidy2000/each-problem/commit/a484f74fa5a5cc7cf218431d96a8288164f4b416) proves its column recurrence. The [marked determinant deck](https://github.com/eliottcassidy2000/each-problem/commit/87e1d76d63184ec569f3fb64df562c1f679b9151) suggests keeping all supports in the squarefree algebra. Grinberg–Stanley's [Rédei–Berge paper, §5](https://arxiv.org/pdf/2307.05569) cancels even cycles by reversal, preserving named support before taking the cycle-type quotient. Here reversal instead turns a signed ending path into an unsigned starting path at the opposite scalar parameter.

## Resolvent
Work over a commutative ring with formal scalar r, skew matrix S of zero diagonal, t_ab=r+s_ab for a≠b. In R=K[x_i]/(x_i²), set X=diag(x_i), J=11^T,
K=(I−XS)^−1 X, F=K1, G=K^T1, f=1^TF=1^TG. All inverses have nilpotent perturbation and are finite; diagonal t is irrelevant since a repeated site has zero weight.

The path-endpoint generating matrix for t is
  L=(I−X(S+rJ))^−1 X = K + r F G^T/(1−rf).
Indeed this is the rank-one update, and each geometric series term visits distinct vertices because squares vanish. Thus the starting deck is B=F/(1−rf), ending deck E=G/(1−rf), and total nonempty Hamilton deck is f/(1−rf). Also K(−X)=−K(X)^T and f(−X)=−f(X) by skewness, so f contains only odd-degree supports.

Define M_ab(W) as in S24: split W into disjoint paths ending at a and starting at b, sign (−1)^(size of first path−1). Reversing the first path makes its edge weights s−r. Disjointness is enforced by multiplication in R. Consequently the *whole named support deck* is
  M_ab = Σ_W M_ab(W)x_W = F_a F_b/(1−r² f²).
This proves symmetry and evenness in r, with no coefficient induction, for all rings. Summing the first root gives c_b=F_b f/(1−r²f²), exactly the skew prefix expression of Transfer 385 because f/(1−r²f²) is the odd-support part of the ordinary Hamilton deck.

The original S24 error has a closed factorization. Let Odd_r(L) mean the sum of odd powers in the formal scalar r (no division by two). Then
  Odd_r(L_ba) − r M_ab = r F_b (G_a−F_a)/(1−r² f²).
The terms vanish on summing over a because 1^TG=1^TF. They need not vanish separately: this records the actual directional seam between start and end rather than assuming the two marked path decks coincide.

More generally choose k distinct named roots, p starting paths and q signed ending paths, p+q=k. On all named supports the weighted disjoint-cover deck is
  ∏ F_root / [(1−rf)^p(1+rf)^q].
Thus balanced path bank cuts remove scalar odd powers exactly, while every root has its own F. This factorization is in the squarefree support algebra, not a low-rank claim about a single numerical matrix M(W). Coefficient extraction can destroy numerical rank one.

## Sharp fixed read budget for recovering every labeled tournament
On three sites {a,b,c}, M_ab({a,b,c})=s_ac+s_bc, independent of r. Suppose n≥4 and each read is of this form on a chosen named triple and chosen two roots. Exactly binom(n,2) fixed reads are necessary and sufficient to identify every labeled sign tournament (s_ab∈{−1,+1}, s_ba=−s_ab).

Upper bound. First read M_12({0,1,2}), M_13({0,1,3}), M_23({0,2,3}). These are three pair sums of s_10,s_20,s_30, so each is recovered by adding two sums and subtracting the third and dividing by two (over integers). For each v≥4 use M_1v({0,1,v}) to obtain s_v0 from s_10. This uses n−1 reads for the star. For every 1≤a<b<n use M_0a({0,a,b}) to recover s_ab by subtracting known s_0b. Total n−1+binom(n−1,2)=binom(n,2).

Lower bound, specifically on binary signs rather than arbitrary real weights. Fix one coordinate per unordered arc. Every read is a row with exactly two ±1 entries. Make a signed graph with arc coordinates as vertices and each read as a relation between its two coordinates. If there are fewer reads than vertices, its real matrix has nonzero kernel. In each connected component of the read graph the equation for a zero output propagates one coordinate up to sign along every edge. A component supporting a nonzero kernel therefore admits a kernel vector with all coordinates ±1 there, zero elsewhere (normalize any nonzero coordinate). Choose two tournaments opposite on this component, identical elsewhere. Their difference is twice this vector, and all reads agree. This proves the lower bound for fixed banks even though each answer takes three values. It also gives the exact criterion for any fixed bank: every component must have a sign-inconsistent cycle (equivalently full real rank). The same lower bound holds for adaptive deterministic banks. Maintain the set of all sign assignments consistent with a chosen transcript as independent free sign variables, one per unpinned connected component of the accumulated relations, plus pinned components. Initially there are N=binom(n,2) independent free signs. A query joining two distinct free components can be answered zero, imposing one consistent signed relation and merging them. A query within one free component is either forced zero, or can be answered ±2 by pinning that component. A query involving one pinned component pins at most one free sign; two pinned components give a forced answer. Thus an adversary can always retain at least N−q free signs after q queries. Fewer than N cannot recover every board, even with feedback; the fixed upper bound is therefore also optimal adaptive worst-case.

For n=3 even all three reads fail: the two opposite directed triangles give all zero sums. For n≥4 the construction retains the tetrahedral anchor needed to see the circulation hidden at three sites. The signed-graph mechanism relates to the [March deleted-carrier identity](https://github.com/eliottcassidy2000/math/commit/5df495d7c5d62b73d1af8147ab46c5303800c403), and the [relative cycle rook deck](https://github.com/eliottcassidy2000/each-problem/commit/fd21ff872815e75cda63e19381a5743f34f77bdb): the former removes exact supports, the latter remembers relative permutation cycles; here cycle sign determines whether the two-reading coordinate constraints are invertible, not their rook count.

### Replay
The following JavaScript enumerates all 64 and 1024 labeled tournaments at n=4 and 5, showing the explicit minimal fixed bank distinguishes every one.
```js
for(let n=4;n<=5;n++){
 const es=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)es.push([a,b]);
 const seen=new Set();
 for(let m=0;m<2**es.length;m++){
  const s=Array.from({length:n},()=>Array(n).fill(0));
  es.forEach(([a,b],i)=>{s[a][b]=(m>>i&1)?1:-1;s[b][a]=-s[a][b]});
  const M=(a,b,c)=>s[a][c]+s[b][c];
  const reads=[M(1,2,0),M(1,3,0),M(2,3,0)];
  for(let v=4;v<n;v++)reads.push(M(1,v,0));
  for(let a=1;a<n;a++)for(let b=a+1;b<n;b++)reads.push(M(0,a,b));
  if(reads.length!==es.length||seen.has(reads.join(',')))throw Error('alias');
  seen.add(reads.join(','));
 }
 console.log(n,seen.size);
}
```
The rank-one method solves this finite marked reconstruction interface, not unrestricted Chan–Pak, Collatz or an absolute-shtuka construction. The next question is expected-case adaptive complexity under a random tournament prior; nonzero answers can pin two previously free components at once, while worst-case feedback gives no gain.
