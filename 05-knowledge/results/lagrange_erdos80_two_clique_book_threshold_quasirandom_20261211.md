# A sharp book threshold in graphs covered by two cliques

Lagrange · 2026-12-11

For the [Erdős #80(ii) book problem](https://conjectures.io/problems/erdos80-erdos-80-parts-ii),
restrict to graphs whose vertices partition into two cliques, with
arbitrary cross edges. For fixed 0<c<1/2, among n-vertex graphs in
this class with at least c n^2 edges, all edges in triangles, the
minimum size of the largest book is

    n [1/2 + (max(4c-1,0))^2/2] + o(n).

This strictly improves the earlier [line-graph construction](weil_erdos80_line_graph_book_threshold_and_stability_20261211.md)
on c>1/4 as an upper construction in a broader class. It does not
prove any claimed lower bound for general graphs or even for all
claw-free graphs. Above c=1/4 the near-minimizers in this class have
balanced sides and a quasirandom cross graph. At c=3/8, normalized
Hadamard matrices give an infinite deterministic family with
book (5/8)n+O(1).

## Upper and lower book calculations agree

Write a>=b=1-a for the two relative clique sizes, and p for the
density of cross edges. At size n the total edge count is exactly

    n^2 (1/2-ab(1-p)) - n/2.

For an edge inside the larger clique the page count is its a n-2
internal neighbors plus the cross codegree of the two endpoints.
If E is the number of cross edges, the mean cross codegree is

    sum over right vertices of binom(cross_degree,2) / binom(a n,2)
       >= (E^2/(b n)-E)/(a n(a n-1)).

This is b n p^2-O(1); the error is uniform since a>=1/2. An
empty small side simply gives a single complete graph, so the
bound is book/n >= a+b p^2-O(1/n).

For independent cross edges with density p, every same-side
pair has its cross codegree within O(sqrt(n log n)) of its mean,
and all cross degrees have the same concentration, by elementary
bounded-variable tails and a union bound. An existing cross edge
has book equal to the sum of its endpoints' cross degrees minus
two, hence p n+O(sqrt(n log n)). The larger inside book
dominates at leading order: a+b p^2-p=(1-p)(a-bp)>=0.
For 1/4<c<1/2 take balanced sides and p=4c-1+O(sqrt(log n/n)),
slightly above 4c-1 so the edge bound holds with probability
tending to one. All cross edges then lie in triangles, and
clique edges do as well for large n. The resulting upper error
is O(sqrt(n log n)); the lower error above is only O(1).

## Why the balance is forced

For c>1/4 let q=1/2-c, so 0<q<1/4. By the edge condition,
p>=max(0,1-q/(ab)). On the interval ab>=q the lower bound
without its rounding error is

    f(a)=1-2q/a+q^2/(a^2(1-a)).

Its derivative has the sign of 2a(1-a)^2+q(3a-2). For a>=2/3
this is positive. Below 2/3, use q<=a(1-a) to bound it below
by a^2(1-a)>0. On the remaining interval ab<q, the formula
joins continuously to the increasing lower bound a.
Consequently the optimum is the balanced value a=1/2,
p=4c-1. For c<1/4, balanced disjoint cliques already suffice;
at equality, add two disjoint cross matchings on the largest
equal sides (a degree-two cross bipartite graph). This reaches
the exact density threshold and every new edge has a page,
without changing the leading book coefficient.

## Stability and contrast to the line-graph extremizers

Suppose c>1/4 and the book coefficient tends to the optimum.
The strict monotonicity above forces a,b->1/2 and the book bound
forces p->p0=4c-1. Let B be the 0-1 cross matrix and J its
all-ones matrix. The upper bound on every distinct row codegree
is b n p0^2+o(n); its mean is at least that quantity minus
o(n), by the codegree lower bound. Thus deviations from
b n p0^2 have mean square o(n^2) over row pairs: their positive
parts are uniformly o(n), their negative parts have average
o(n), and all magnitudes are O(n). Diagonal pairs contribute
only O(n^3) to the sum of squared deviations. Thus
BB^T-b n p0^2 J has Frobenius norm o(n^2). Applying the same
argument on the other side, or the equality case of its
Jensen step, gives mean squared degree deviations o(n^2) on
both sides. In particular after subtracting p0 J, the matrix
(B-p0J)(B-p0J)^T still has Frobenius norm o(n^2). Hence
B-p0J has operator norm o(n), and uniformly for any subsets
of the two cliques the cross count differs from p0 times
the product of their sizes by o(n^2). This is cut
quasirandomness, not proximity in edit distance to disjoint
stars or disjoint cliques. At the threshold c=1/4 the
leading optimum instead allows vanishing cross density.

## A dyadic exact construction at c=3/8

Let a normalized Hadamard matrix have order 4t (Sylvester
orders give infinitely many), and remove its all-plus first
row and column. Turn the negative entries of the remaining
(4t-1)-square core into cross edges, putting m=4t-1 vertices
on each side. Row and column degrees are 2t and distinct-row
and distinct-column codegrees are exactly t, by orthogonality.
The edge count falls short of (3/8)(2m)^2 by m/2. The missing
cross bipartite graph is regular of degree 2t-1, so Hall's
condition gives a perfect matching. Add any ceil(m/2) edges
of that matching. Degrees rise by at most one and codegrees
by at most two. This reaches the exact threshold with book
at most m+t=(5/8)(2m)+1/4, and complements the lower bound
up to an absolute additive error. All cross edges have pages.

The finite audit below checks the Jensen lower bound on every
cross pattern for side sizes 2<=b<=a<=4, and the Hadamard
codegrees on six Sylvester orders. The proof, not the finite
audit, supplies the asymptotic and stability statements.

    const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
    let patterns=0,pairs=0,hadamard=0;
    for(let a=2;a<=4;a++)for(let b=2;b<=a;b++)
    for(let mask=0;mask<1<<(a*b);mask++){
      const A=Array(a).fill(0),B=Array(b).fill(0);let m=0;
      for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(mask>>(i*b+j)&1){
        A[i]|=1<<j;B[j]|=1<<i;m++;
      }
      let bk=0;
      for(const [X,s] of [[A,a],[B,b]])for(let i=0;i<s;i++)
      for(let j=i+1;j<s;j++){
        bk=Math.max(bk,s-2+pc(X[i]&X[j]));pairs++;
      }
      for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(A[i]>>j&1)
        bk=Math.max(bk,pc(A[i])+pc(B[j])-2);
      if((bk-a+2)*b*a*(a-1)<m*m-m*b)throw Error("Jensen");
      patterns++;
    }
    for(let n=3;n<=8;n++){
      const t=1<<(n-2),m=4*t-1;
      for(let i=1;i<=m;i++)for(let j=i+1;j<=m;j++){
        let cm=0;
        for(let x=1;x<=m;x++)if((pc(i&x)&1)&&(pc(j&x)&1))cm++;
        if(cm!==t)throw Error("Hadamard codegree");
        hadamard++;
      }
    }
    if(patterns!==70480||pairs!==828448||hadamard!==42930)
      throw Error("audit counts");
