# The 729 boundary reduces to alternating balanced circuits of at most 38 physical rows

This is a finite combinatorial reduction, **not** a convergence argument. We use the equivalence recorded in [Principia's Collatz campaign, verified.parquet at 3cb98a97, zero-based record 3369, PowerBoundarySummable.open_steps_iff](https://huggingface.co/datasets/principia-math/collatz-campaign/tree/3cb98a97e88251b7b290135ff993662ae8d0a11d). For either fixed orientation the marks are failures of reachability transfer on the two endpoints $1+729u,2+729u$ for positive $u$. The source requires summability of the reciprocals of the actual failed rows, not one representative per phase. We use its statement as an input, not a new Lean verification.

## Two endpoint labels

Work on $X\le u<2X$ with $X=2^j$. For each endpoint $x$ take the label
$$\ell(x)=(T^t x,k_t(x)),\qquad t=2n\lceil\log_2(n+1)\rceil,\quad n=\lceil\log_2(729X)\rceil.$$
Here $T$ is the shortcut Collatz map and $k_t$ counts odd letters. Make a bipartite multigraph: left and right copies of the labels, one edge per row, joining the labels of its two endpoints. By [finite balanced packing](https://github.com/eliottcassidy2000/math/blob/3ead7875b7475bbb1dff4536206018265f356def/research/collatz-finite-balanced-image-packing-and-critical-phase-reciprocals.md) its vertex count is
$$v\ll X^\theta/(1+j)^{3/2},\qquad \theta=H_2(\log_3 2)=0.949955527\ldots <19/20.$$
A label has one reachability truth value, but equality of the two labels of a row is not required for equality of their truth values.

An alternating circuit consists of distinct rows $u_1,\ldots,u_{2a}$ such that consecutive pairs share alternately the left and the right label, closing cyclically. Require a simple cycle on the two copies of the labels, allowing a parallel pair for $a=1$. Call it failed if all its rows fail in the chosen orientation.

**Theorem.** For each dyadic shell take *any maximal edge-disjoint family of failed circuits with $1\le a\le19$*. The reciprocal mass of all remaining failed rows, summed over all shells, is finite. Thus the source's required series converges iff the sum of $1/\min_i u_i$ over the chosen circuits converges. Equivalently if $M_j$ is the maximum size of such a disjoint family then the required test is $\sum_j 2^{-j}M_j<\infty$.

**Proof.** The residual failure graph is simple with girth greater than 38. If it has $e>0$ edges, delete vertices of current degree below $e/v$ until none remain. Not all edges can be removed since fewer than $v(e/v)$ would be lost. If $e/v>2$, from any remaining vertex the paths without immediate reversal to depth 19 have no collisions (a collision gives a cycle of length at most 38). Hence $v\ge(e/v-1)^{19}$. In all cases $e\ll v^{20/19}$. The leftover reciprocal cost per shell is
$$O\left(2^{-j(1-20\theta/19)}(1+j)^{-30/19}\right),$$
summable even at equality $\theta=19/20$. Each selected circuit has total mass between $1/\min_i u_i$ and $38/\min_i u_i$. This proves both formulations. In particular 38 is the first even length at which this **particular exponent comparison** works; it is not a lower bound on the best possible length.

A second restriction comes for free: discard all edges incident to a current vertex of degree below $X^{1-\theta}(1+j)^{1/2-\epsilon}$, iterating to exhaustion for any fixed $\epsilon>0$. Their mass is $O((1+j)^{-1-\epsilon})$ per shell since each vertex is charged once. Then perform the circuit removal in the remaining core. Thus the required circuit test can be confined to rows sharing **both** labels separately with many other failures.

## Why not simply exclude joint collisions?

There are whole affine families where even the joint pair of labels collapses many rows **onto another adjacent 729 row**, with both odd counts equal. Let $h\ge0$ be integral. Take
$$V=\{5410921,5410192,3980623,3660592,1544305\},\qquad a=417+729h.$$
Then the five distinct positive indices
$$u_v=(v-1+2^{51}a)/729,\qquad v\in V,$$
all reach the ordered boundary pair at index $U=3^{12}a$ in 51 shortcuts, with 18 odd steps on each side. Indeed every $v$ has the same required residue modulo 729, and $(v,v+1)$ reaches $(1,2)$ with these clocks. Adding $2^{51}a$ preserves all parity letters and adds $3^{18}a$ to both targets. Hence each input row has precisely the same reachability pair as row $U$, in either orientation. The five rows are close together, though the general dyadic theorem uses only those in one shell. A smaller double example uses $t=28,k=11,a=65+729h$ and $V=\{1265,536\}$. This proves conditional propagation of a failure on the stated target progression, not that any such failure exists.

```python
def step(x,t):
 k=0
 for i in range(t):
  k+=x%2
  x=(x if x%2==0 else 3*x+1)//2
 return x,k
for t,k,r,V in [(28,11,65,[1265,536]),(51,18,417,[5410921,5410192,3980623,3660592,1544305])]:
 for v in V:
  assert (v+2**t*r)%729==1
  for j in [0,1]:
   assert step(v+j,t)==(1+j,k)
   for h in range(10):
    a=r+729*h
    assert step(v+j+2**t*a,t)==(1+j+3**k*a,k)
 print(t,k,3**(k-6)*r,3**k,[(v-1+2**t*r)//729 for v in V])
```

The graph and its short candidate cycles are computable. Identifying failed cycles is not assumed computable by the clock. In particular, an arbitrary maximal family in the **unlabeled-by-truth** graph cannot replace a maximal family in the failed subgraph. The unresolved step is to control reciprocal mass of jointly oriented failed circuits, not just their abstract existence.