# The best small fixed read of a random tournament is a star

Let $R=H/(n!/2^{n-1})$ for a uniform labeled tournament. An observer fixes a set $E$ of unordered pairs and learns their arc orientations. Its best mean-square predictor is $\mathbf E[R\mid E]$, where the conditioning means the revealed signs, and its explained variance is $V(E)=\operatorname{Var}(\mathbf E[R\mid E])$.

**Results.** If $E$ contains $q\le n-1$ pairs, the best fixed read is exactly a $q$-edge star, with explained variance
$
V_{\max}(q)=\frac{4}{n^2(n-1)^2}\binom q2 .
$
The only other nontrivial tie is the triangle when $q=3$. For arbitrary budgets and every $E$, the fraction of variance explained is, uniformly up to relative $O(1/n)$, the fraction of wedges that the read contains. This is not an adaptive-query claim or a deterministic approximation on each tournament.

## Fourier sampling rule

Use the [even-path-forest Fourier formula](https://github.com/eliottcassidy2000/math/blob/e027a2e812c4389131a2621418b3c72f584fd23a/research/random_tournament_hamilton_paths_triangle_fourier_expansion_20261213.md). Each nonconstant support is a union of vertex-disjoint even-length paths: with $2k$ edges and $c$ components its Fourier coefficient has magnitude $2^c/(n)_{2k}$. Conditioning on revealed signs retains precisely the supports wholly in $E$; by orthogonality, square the coefficients and sum. The degree-two supports are wedges, each with coefficient magnitude $a=2/(n)_2$. Denote their count in $E$ by $w(E)$, and the total $w_* = n\binom{n-1}{2}$. Let $B_n$ be the total squared norm at degrees four and higher.

Here is a useful uniform estimate. In a fixed representative of **each** surviving support shape, select some wedge. Under uniform relabeling it is a uniform wedge of the complete graph. The entire support cannot lie in $E$ unless that wedge does, so independently of the support size the fraction retained is at most $w(E)/w_*$. Consequently
$
a^2w(E)\le V(E)\le a^2w(E)+(w(E)/w_*)B_n .
$
The archived Fourier estimate gives $B_n=O(n^{-2})$, and $a^2 w_*\sim 2/n$. This yields the asserted relative accuracy uniformly, including $V(E)=0$ when $w(E)=0$. For example, observing the induced arcs on $m$ vertices explains a fraction $(m)_3/(n)_3$ up to relative $O(1/n)$, while a star of $n-1$ arcs explains a fraction $(1+O(1/n))/n$. A uniformly scattered set of $n-1$ arcs explains only $(4+o(1))/n^2$ on average: the mean fraction of wedges retained is exactly $(n-1)_2/(\binom n2)_2$.

## Why maximizing wedges decides the exact small-budget optimum

Every support of degree four or higher also contains a pair of vertex-disjoint edges. Select such a pair in each shape and repeat the uniform relabeling argument. If $s(E)$ counts disjoint pairs in the observation graph, and $s_*=3\binom n4$, then for $n\ge4$
$
V(E)\le a^2w(E)+\frac{s(E)}{s_*}B_n
     =a^2\binom q2-\left(a^2-\frac{B_n}{s_*}\right)s(E).
$
The coefficient of $s(E)$ is strictly positive. Indeed the all-degree bound from the path-count paper gives degree $2k$ mass at most $(3e^2/n)^k$; for $n\ge64$, bound $e^2<8$ and sum from $k=2$ to get $B_n\le9/40$. This is smaller than $a^2s_*=(n-2)(n-3)/(2n(n-1))$. At $4\le n\le63$ the following exact integer check verifies the same strict inequality directly.

A star attains $s(E)=0$, has all pairs of edges adjacent, and leaves no higher-degree Fourier support. A pairwise-intersecting family of graph edges is a star or lies in a triangle: pick intersecting edges $uv,uw$; the only edge not through $u$ that meets both is $vw$, after which there can be no fourth edge. Thus the only non-star tie at $q\le n-1$ is the full triangle at $q=3$. At $n=3$ the permitted budgets are at most two, when all pairs already intersect.

On a star of $q$ revealed incident edges with win signs $y_e=\pm1$ pointing away from its center, the conditional predictor itself is
$
\mathbf E[R\mid(y_e)]=1+\frac{q-(\sum_e y_e)^2}{n(n-1)}.
$
Thus a *single partial score* retains everything this optimal fixed read knows about the conditional mean. The rest of the random tournament need not be reconstructed.

### Exact small-order inequality

Multiply the Fourier masses by $(n!)^2$. Using the path-forest count from the cited paper gives an entirely integer replay.

~~~js
const f=[1n];
for(let i=1;i<=64;i++) f[i]=f[i-1]*BigInt(i);
const C=(n,k)=>f[n]/(f[k]*f[n-k]);
for(let n=4;n<=63;n++){
 let B=0n;
 for(let k=2;2*k<n;k++) for(let c=1;c<=Math.min(k,n-2*k);c++){
   const count=(f[n]/f[n-2*k-c])*C(k-1,c-1)/(2n**BigInt(c)*f[c]);
   B+=count*4n**BigInt(c)*f[n-2*k]**2n;
 }
 if(B>=12n*C(n,4)*f[n-2]**2n) throw Error(String(n));
}
~~~
