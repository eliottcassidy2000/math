---
status: PROVED
scope: Two sharp book thresholds under clique-partition incidence bounds; Erdős 80(ii) remains open
date: 2026-12-11
---

# Book size changes regime at square-root clique incidence

For an \(n\)-vertex simple graph \(G\), let \(e\) be its edge count and
\(B=\max_{xy\in E}|N(x)\cap N(y)|\) its largest book size.
A clique partition \(\mathcal C\) means an **edge** partition into
complete subgraphs with at least two vertices. Let
\[
 T=\sum_{C\in\mathcal C}|C|,\qquad r=T/n.
\]
Thus \(r\) is the average number of cliques containing a vertex.
Equivalently the graph is the intersection graph of a linear
hypergraph, with one hyperedge per graph vertex and one point per
clique. The parameter here is average, not maximum, hyperedge size.

**Two sharp regimes, at fixed \(0<c<1/2\) and \(e\ge cn^2\).**

1. If \(r=o(\sqrt n)\), the exact asymptotic minimum is
   \(t_c n+o(n)\), where \(F(t_c)=2c\) and
   \(F(t)=k t^2+(1-kt)^2,\ k=\lfloor1/t\rfloor\).
   Near-minimizers are within \(o(n^2)\) edge edits of the disjoint union
   of the prescribed cliques of relative sizes \(t_c,\ldots,t_c,1-kt_c\).
   This extends [Weil's line-graph threshold](https://github.com/eliottcassidy2000/math/commit/06ec9253b6502834cc3ad7385340682f43eb7f21)
   to growing and highly nonuniform incidence.
2. If \(r=o(n)\), the sharp minimum is **\(4c^2n+o(n)\)**. There is an
   explicit affine-plane family already with \(r\sim 2c\sqrt n\).
   Near equality forces dense quasirandomness, in the sense that
   \(\|A_G-2cJ\|_{\rm op}=o(n)\), where \(A_G\) is the adjacency matrix
   and \(J\) the all-ones matrix. This is cut/spectral stability, not
   proximity in edge-edit distance to a single fixed graph.

The extremizers have every edge in a triangle; the lower bounds use
only the partition. The transition from the clique-union coefficient
to the quasirandom coefficient is real since \(t_c\ge2c>4c^2\).
It does not treat arbitrary partitions with \(r=\Theta(n)\),
and does not settle [Erdős #80(ii)](https://conjectures.io/problems/erdos80-erdos-80-parts-ii).
For unrestricted graphs the [Fox–Loh constructions](https://arxiv.org/abs/1106.0290)
give subpolynomial books at fixed densities below \(1/4\).

## Almost-disjoint macroscopic cliques when \(r=o(\sqrt n)\)

Distinct partition cliques intersect in at most one vertex. For any
\(h\) of them, their size sum is at most \(n+\binom h2\), by summing
the pair overlaps at every graph vertex. Put
\(\eta=(n\max(1,r))^{-1/3}\) and call a clique large if its size is
at least \(\eta n\). Here \(n\eta^2\to\infty\) and \(\eta r\to0\).
There cannot be \(\lceil2/\eta\rceil\) large cliques: their sum would
be at least \(2n\) but the union overlap bound would give
\(n+O(\eta^{-2})<2n\). Thus the total large-clique size is at most
\(n+O(\eta^{-2})\). The other cliques have squared-size sum
at most \(\eta n T=o(n^2)\).

Any clique of size \(s\ge2\) gives a book of size at least \(s-2\).
The graph's edge count is exactly \(\sum_C \binom{|C|}{2}\).
Hence
\[
 \frac{2e}{n^2}\le F((B+2)/n)+O(\eta r+1/(\eta^2 n)), \tag{1}
\]
interpreting \(F(1)=1\). To obtain this, normalize the large-clique
sizes by \(n\), trim their mass to one (changing the square sum by
at most twice the trimmed amount), and maximize the square sum for
entries capped at \((B+2)/n\). Moving mass to fill the largest
available coordinate yields the unique sorted maximizer of \(F\).
Disjoint cliques give matching constructions as in the line-graph case.

If \(B/n\to t_c\), take a subsequential ordered limit of the
large-clique normalized sizes. The square-sum tails after the first
\(k\) are uniformly \(O(1/k)\) because total mass is \(1+o(1)\).
The limit must realize \(F(t_c)\) by (1), and hence must be the
specified maximizing sizes. The finitely many large limiting cliques
then cover \(n-o(n)\) vertices with only \(O(1)\) repeat vertices.
Edges outside these cliques number \(o(n^2)\) by the convergence of
square sums and the cap. Deleting those edges and cleaning the
exceptional vertices gives the claimed edit stability.

## A finite book inequality from the full clique incidence count

For one partition clique \(C\) of size \(s\ge2\), write
\(d_C=s^{-1}\sum_{x\in C}d_G(x)\). Let \(h_z=|N(z)\cap C|\);
it includes \(z\in C\) with the ordinary no-loop convention.
Double count common neighbors and use Cauchy–Schwarz:
\[
 B s(s-1)\ \ge\ \sum_z h_z(h_z-1)
 \ \ge\ \frac{s^2d_C^2}{n}-s d_C.
\]
Therefore \(d_C^2-(n/s)d_C\le Bn\), so
\(d_C\le\sqrt{Bn}+n/s\). Multiply by \(s(s-1)\) and sum on \(C\).
The identity \(\sum_{C\ni v}(|C|-1)=d_G(v)\) then gives
\[
 \frac{4e^2}{n}\le\sum_v d_G(v)^2
       \le 2e\sqrt{Bn}+n\sum_C(|C|-1)
       \le 2e\sqrt{Bn}+nT .
\]
For any nonempty graph and any such partition this yields
\[
       \sqrt{B/n}\ \ge\ \frac{2e}{n^2}-\frac{T}{2e}. \tag{2}
\]
This proves the sharp lower coefficient in regime 2. For example,
any prospective sublinear-book graph of this fixed density needs
\(T\ge(4c^2-o(1))n^2\) in **every** clique partition, already by
this finite inequality. The two incidence regimes use different
mechanisms: shared mass for (1), degree-weighted common neighbors for (2).

## Affine directions attain the second coefficient at square-root incidence

On the \(q^2\) points of \(\mathbb F_q^2\), choose \(k\) directions and
put a clique on each affine line in one of those directions.
Every pair of points lies on a unique line; this is an edge partition
with exactly \(k\) cliques per point. All edges are in triangles
when \(q\ge3\). The degree is \(k(q-1)\), and every edge has
\[
                    B=q-2+(k-1)(k-2)
\]
pages. Indeed, for an edge \(xy\) the line of \(xy\) contributes
\(q-2\) points. An off-line common neighbor is the unique intersection
of a selected direction through \(x\) and a distinct selected
direction through \(y\), both different from the direction of \(xy\).
Taking \(k/q\to2c\) from above achieves the coefficient \(4c^2\).
For arbitrary sufficiently large \(n\), take a prime \(q\le\sqrt n\)
with \(q/\sqrt n\to1\), pad by isolates, and choose the least \(k\)
with \(q^2 k(q-1)/2\ge cn^2\). This still has \(k/q\to2c\) and
\(k\le q+1\) eventually. It also exhibits why one cannot strengthen
the first regime to all \(r=O(\sqrt n)\).

## Spectral rigidity at the affine coefficient

Assume \(e\ge cn^2\), \(T=o(n^2)\), and \(B/n\to4c^2\).
By (2) the density \(2e/n^2\to\alpha=2c\).
Delete vertices belonging to more than \(\sqrt T\) partition cliques;
there are at most \(\sqrt T=o(n)\) of them. Discard singleton
remainders from the partition. The induced surviving graph has
\(m=n-o(n)\) vertices, \(2e'=(\alpha+o(1))m^2\), codegrees at most
\(B\), and maximum clique incidence \(o(m)\).

For its clique membership matrix \(R\), the adjacency matrix is
\(A'=RR^\top-\operatorname{diag}(r_v)\) because each edge occurs once.
The negative eigenvalues are thus all bounded below by \(-o(m)\)
and the sum of their cubed magnitudes is at most
\(o(m)\operatorname{Tr}(A'^2)=o(m^3)\).
On the other hand
\[
 \operatorname{Tr}(A'^3)=\sum_{xy\text{ oriented edge}}|N(x)\cap N(y)|
                 \le 2e'B=(\alpha^3+o(1))m^3.
\]
The largest eigenvalue has \(\lambda_1\ge2e'/m=(\alpha+o(1))m\).
It follows that \(\lambda_1=(\alpha+o(1))m\) and all other
eigenvalues are \(o(m)\) in absolute value. The Rayleigh quotient
of the normalized all-ones vector is also \((\alpha+o(1))m\),
so it lies within \(o(1)\) in Euclidean norm of a top unit
eigenvector after fixing its sign. Therefore
\(\|A'-\alpha J_m\|_{\rm op}=o(m)\).
Restoring \(o(n)\) vertices changes the padded adjacency and the
corresponding all-ones block only on \(o(n^2)\) entries, hence by
\(o(n)\) in Frobenius and operator norm. This proves the claimed
stability of all cut densities.

## What a potential sublinear-book counterexample must hide

When \(B=o(n)\), the total triangle count is \(o(n^3)\).
The [triangle removal lemma](https://annals.math.princeton.edu/2011/174-1/p17)
then gives a single set of \(o(n^2)\) edges whose removal makes the
graph triangle-free. Every partition clique of size at least three
must lose at least a third of its edges by Mantel (apply the floor
bound \(\lfloor s^2/4\rfloor\) inside the clique). Since the partition
edge sets are disjoint, the total number of edges in all such cliques
is \(o(n^2)\), **uniformly over all partitions**. Thus in fact
\(T=2e-o(n^2)\): asymptotically, any partition must use single edges
for almost all its mass. This qualitative observation does not give
a logarithmic lower bound outside the promised regimes.

## Exact affine replay

All nonempty direction sets over the prime fields of orders 3, 5
and 7: 333 choices and 6,976 translated edge checks, with the
incidence inequality also checked. This replay is only for the
construction and its normalizations.

~~~javascript
let batches=0,edges=0;
for(const q of [3,5,7]){
  const n=q*q;
  const mask=(u,v)=>{const dx=(v%q-u%q+q)%q,dy=(Math.floor(v/q)-Math.floor(u/q)+q)%q;if(!dx)return dy?1<<q:0;for(let s=0;s<q;s++)if(dx*s%q===dy)return 1<<s;};
  const M=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>mask(u,v)));
  for(let S=1;S<1<<(q+1);S++){
    const k=S.toString(2).replace(/0/g,"").length,B=q-2+(k-1)*(k-2),d=k*(q-1),T=n*k,e=n*d/2;
    if(d>Math.sqrt(B*n)+n*T/(2*e))throw Error("incidence");
    for(let v=1;v<n;v++)if(M[0][v]&S){
      const observed=M[0].reduce((a,m,w)=>a+((m&S)&&(M[v][w]&S)?1:0),0);
      if(observed!==B)throw Error("net codegree");
      edges++;
    }
    batches++;
  }
}
console.log({batches,edges});
~~~

The still-open boundary for this approach is high average clique
incidence. The conjecture asks for a logarithmic lower bound
without any clique-partition promise, not for either of the
restricted optima above.
