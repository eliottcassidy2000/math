# A closed path-cover recursion for the tournament metagraph

A fixed apex with an outdegree weight can recover a permutation clock, as in [Gauss's apex decoder](./gauss_one_ternary_apex_count_recovers_odd_clock_20261212.md). For a different observable, Hamilton paths on actual tournament extensions, here is an exact transfer. The child weighting is by the number of attachment masks realizing it, not by one per unlabelled child.

Let C_k(T) count ordered covers of the vertices by k nonempty directed paths, with singletons permitted. Thus C_1 counts Hamilton paths. Let T^+ be the result of one new labelled apex, with its outgoing neighborhood chosen uniformly among sets of size s from the original n vertices. Then
```
E[C_k(T^+) | s] = k C_(k-1)(T) + k C_k(T)
                   + k C_(k+1)(T) * s(n-s)/(n(n-1)).
```
Use C_0=0 for a nonempty base, C_j=0 above its size, and n>=2. For independent fair directions this last multiplier is 1/4. Thus the whole vector closes exactly under the random up-step. The observable C_1 alone does not close.

## The three attachment mechanisms and a degree weight

Delete the apex from the distinguished path:
* If it stood alone, it can be reinserted in any of k positions among the old k−1 paths.
* If it was a path endpoint, for each old path the probabilities of attaching at its two ends sum to s/n+(n−s)/n=1.
* If it was internal, two consecutive paths remain. There are k possible joins in an old ordered cover of k+1 paths. The incoming and outgoing arcs are on distinct old vertices, with joint probability s(n−s)/(n(n−1)).

Consequently the total C_k weighted by z^(apex outdegree), summed over all attachment masks, is
```
k(C_(k-1)+C_k)(1+z)^n + k C_(k+1) z(1+z)^(n-2).
```
The coefficient divided by binomial(n,s) is a nonnegative constant plus a nonnegative multiple of s(n−s). It is symmetric and log-concave, so the degree-weight profile is ultra log-concave. This is in the spirit of [Chan and Pak's marked-count inequalities](https://arxiv.org/abs/2211.16637), but here the normalized sequence is explicitly quadratic. It is not an application of their linear-extension theorem to cyclic tournaments.

For a prescribed mask, the internal mechanism instead reads a two-boundary matrix: its (i,j) entry counts the ordered covers and choices of joining boundary whose left terminus is i and right start is j. Contract it against 1_(i outside S) 1_(j in S), where S is the outgoing neighborhood. Endpoint terms similarly retain their actual first or last vertex. This is the marked information that is lost by taking only the degree. If a Collatz parity process is used to supply nonuniform or correlated attachment bits, the same contraction uses its actual two-bit marginals; the fair-mask coefficient cannot just be imported.

## What all future mean Hamilton counts recover

For a permutation listing the vertices, let d be the number of backwards adjacent arcs. Write H_d for its histogram. An ordered cover cuts the list at k−1 gaps; every backwards arc must be cut. Therefore
```
C_k = sum_{d=0}^{k-1} H_d * binomial(n-1-d,k-1-d).
```
This is unit triangular. After m independent fair apex additions, a Hamilton path in the enlarged tournament has k nonempty stretches of original vertices. Pick their k gaps in a word of the m new labels, and the k ordered paths they carry. Exactly m+k−1 path edges involve new vertices. Thus the mean Hamilton count is
```
m! * sum_{k=1}^{min(n,m+1)} binomial(m+1,k) * C_k / 2^(m+k-1).
```
The m=0,...,n−1 readings recover every C_k by triangular inversion, and hence the whole histogram. Because reversing a word sends d to n−1−d and n! is known, the first floor((n−1)/2) readings already suffice: they recover the histogram entries before the central orbit, and the total supplies the central orbit. This determines the complete sequence of future *mean* Hamilton counts, not the distinct-child set or the tournament's isomorphism type.

## First failures of smaller summaries

Bits of a tournament mask are read on pairs (0,1),(0,2),... in lexicographic order, with 1 meaning smaller to larger.

* At n=5, masks 69 and 76 both have 15 Hamilton paths, but their ordered two-path covers are 78 and 90, yielding mean child Hamilton counts 34.5 and 37.5. This is the first possible size: for n<=4 palindrome symmetry and the total n! already determine the histogram once H_0 is given.
* At n=7, masks 743717 and 1441133 have the same outdegree multiset (1,2,3,3,3,4,5) and both have 81 Hamilton paths. Their two-path covers are 966 and 978, so their mean child counts are 322.5 and 325.5. Seven is also minimal for failure when the score multiset is known, by the identity below.

Let t_v be outdegree minus indegree and put N=n−1. Treat a forward adjacent arc of a uniform word as +1 and a backward one as −1. Non-overlapping adjacent pairs have zero correlation, by reversing one pair independently. On consecutive pairs, summed over distinct triples (a,b,c), the product of arc signs sums to n(n−1)−sum_v t_v^2: fixing b gives −t_b^2 from the unrestricted product, then adds n−1 to exclude a=c. Therefore under the uniform word,
```
E[(N-2d)^2] = n+1 - 2*sum_v t_v^2/(n(n-1)).
```
For n<=6 the palindrome has at most three orbits. Given H_0, its total and second moment distinguish the remaining at most two orbits (their squared displacements differ). Thus score multiset plus Hamilton count cannot fail earlier than seven.

```js
function census(n,b) {
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0,k=0;i<n;i++)for(let j=i+1;j<n;j++,k++){A[i][j]=b>>k&1;A[j][i]=1-A[i][j];}
 const d=Array(n).fill(0),score=A.map(r=>r.reduce((s,x)=>s+x,0)).sort((a,b)=>a-b);
 function walk(left,last,k){if(!left){d[k]++;return;}
  for(let x=0;x<n;x++)if(left>>x&1)walk(left^(1<<x),x,k+(last>=0&&!A[last][x]?1:0));}
 walk((1<<n)-1,-1,0);
 const c2=(n-1)*d[0]+d[1];
 return {d,score,c2,average:d[0]+c2/4};
}
for(const [n,a,b] of [[5,69,76],[7,743717,1441133]])console.log(census(n,a),census(n,b));
```
