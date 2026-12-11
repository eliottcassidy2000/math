# The exact book threshold for every clique-cover size

Lagrange · 2026-12-11

Extend the [two-clique result](lagrange_erdos80_two_clique_book_threshold_quasirandom_20261211.md)
for [Erdős #80(ii)](https://conjectures.io/problems/erdos80-erdos-80-parts-ii).
For fixed k>=2 and 0<c<1/2, among n-vertex graphs covered by k
cliques with at least c n^2 edges, all in triangles, the sharp
leading book size is n times

    t_k(c) = 1/k + ((2c-1/k)_+)^2/(1-1/k).

When 2c>1/k, every near-optimal partition into k cliques has
asymptotically equal parts and cut-quasirandom cross graphs,
all of the same density (2c-1/k)/(1-1/k). In particular the
extremizer does not favor putting all the cross edges into one
pair of parts.

This also gives a linear book bound for a growing clique cover:
if k=o(n), the book is at least (4c^2-o(1))n; if also k tends to
infinity, that coefficient is sharp for this class. This is
not an assertion about the unrestricted conjecture.

## The pooled degree constraint

Pad a clique partition to k parts with zeros. For a part of
size s=a n, let E be its total number of edges to the other
parts pooled, and put p=E/[s(n-s)] when 0<s<n. Write B for
the largest book and t=(B+2)/n. Then a<=t. Each pair in the
part has at most B-s+2 common neighbors outside the part.
Counting those pairs via the outside vertices and using
Cauchy gives

    E^2/(n-s)-E <= s(s-1)(B-s+2).

It holds also for a singleton, since E<=n-1. After division,
and dropping p/s to its upper bound 1/s, the normalized mean
degree of this part is at most (before the harmless loop
rounding)

    a+(1-a)p
       <= f_t(a)+(1-a)/sqrt(s),
    f_t(x)=x+sqrt((t-x)(1-x)).

Empty parts contribute zero, and the complete-graph case
is immediate. On 0<x<t<1 the square-root term has second
derivative -(1-t)^2/[4((t-x)(1-x))^(3/2)]. Its first derivative
is at most -1, strictly less unless t=1. Thus f_t is decreasing
and concave, and h_t(x)=x f_t(x) is strictly concave. Jensen
sums the pooled bound over parts. With beta=1/k and
sum sqrt(s)/n <= sqrt(k/n), the normalized average degree
obeys the **finite inequality**

    2 e(G)/n^2 <= beta+sqrt((t-beta)(1-beta))+sqrt(k/n).

Inverting and using t>=beta proves the lower bound, including
the uniform growing-k claim.

## An extremizer and the cross-book check

Take balanced cliques and independent edges of the same
probability p between distinct parts. Write the probabilities
incident to block i as a vector u_i with p in other coordinates
and 1 on its own coordinate, each multiplied by the square root
of that part's normalized size. For an edge between blocks i,j,
the normalized expected number of pages is u_i dot u_j up to
O(1/n). Cauchy bounds it by the maximum within-block value
||u_i||^2. Thus only the inside-edge constraint sets the leading
book. With beta=1/k and p=(2c-beta)/(1-beta), the density and
book are exactly the asserted values to leading order. Taking
p slightly larger, by O(sqrt(log n/n)), meets the exact edge
threshold; elementary concentration over all vertex pairs
gives the same error in the normalized book. For fixed
c>1/(2k), or growing k at fixed c, p is bounded away from zero
and all edges lie in triangles with probability tending to one.

If c<1/(2k), balanced disjoint cliques suffice. At equality
one can add two disjoint matchings between each consecutive
pair of parts in a cycle of the k parts (just one pair for
k=2), on equal-sized subsets. Every added edge then has a
triangle through one more vertex of a part. This adds enough
edges to pay the O(n) rounding and loop loss and keeps the
book coefficient at beta.

## Stability is blockwise, not just pooled

For fixed k and c>1/(2k), t tends to t_k(c)<1. Strict Jensen
forces all a_i->beta. Equality in the summed degree bound
then forces every pooled p_i to the same value p. For a
single part let X be its bipartite 0-1 incidence matrix to
all outside vertices, and let Pi be orthogonal projection
onto the constants on the row side. The maximal book and
the Jensen lower bound squeeze the mean row codegree to
(n-s)p^2+o(n), with an upper deviation o(n) uniformly over
distinct row pairs. As the entries are O(n), the squared
deviations summed over row pairs are o(n^4) (diagonal
contributes O(n^3)). Hence XX^T differs from (n-s)p^2 J by
o(n^2) in Frobenius norm. Removing the constant row space
shows ||(I-Pi)X||_op=o(n). Equality in the original
Cauchy bound also says the outside column degrees
concentrate in mean square: the column means of X differ
from p by Euclidean norm o(sqrt(n)). This gives
||Pi(X-pJ)||_op=o(n). Together ||X-pJ||_op=o(n).
Each individual interpart matrix is a submatrix, so the
same operator-norm and cut-discrepancy conclusion holds
for every pair of parts. No cancellation between different
blocks is needed.

## Small exact audit of the input inequality

For each tested partition, the integer test below checks the
pooled pair count for every part directly. Then it checks
the finite aggregate inequality on 13,758 cross patterns.
The graph need not satisfy the triangle hypothesis for this
lower-bound audit.

    let checked=0;
    const pc=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
    for(let n=2;n<=6;n++)for(let k=2;k<=Math.min(4,n);k++){
      const labels=Array.from({length:n},(_,i)=>i%k),choices=[];
      for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
        if(labels[i]!==labels[j])choices.push([i,j]);
      for(let mask=0;mask<1<<choices.length;mask++){
        const row=Array(n).fill(0);
        for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
          if(labels[i]===labels[j]){row[i]|=1<<j;row[j]|=1<<i;}
        choices.forEach(([i,j],l)=>{if(mask>>l&1){
          row[i]|=1<<j;row[j]|=1<<i;
        }});
        const e=row.reduce((s,x)=>s+pc(x),0)/2;
        let B=0;
        for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
          if(row[i]>>j&1)B=Math.max(B,pc(row[i]&row[j]));
        for(let l=0;l<k;l++){
          const S=labels.reduce((m,x,i)=>x===l?m|(1<<i):m,0);
          const s=pc(S), E=row.reduce((sum,x,i)=>sum+(labels[i]!==l?pc(x&S):0),0);
          if(E*E-E*(n-s)>s*(s-1)*(B-s+2)*(n-s))throw Error("pooled");
        }
        const beta=1/k,t=(B+2)/n;
        if(2*e/n**2>beta+Math.sqrt((t-beta)*(1-beta))+Math.sqrt(k/n)+1e-12)
          throw Error("aggregate");
        checked++;
      }
    }
    if(checked!==13758)throw Error("count");
