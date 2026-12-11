---
status: PROVED
scope: Sharp power exponent for bounded-representation subsets of a near-critical independent host; not an unrestricted answer to Erdős 40
date: 2026-12-11
---

# The random-host plateau for bounded sum multiplicities

A \(B_2[g]\) set has at most \(g\) unordered representations of
every integer as a sum of two members, allowing equality of
the two summands. Let \(g\ge1\) be fixed and put
\[
 a=\frac{g}{2g+1}.
\]

**Finite theorem.** In the independent \(p\)-random subset of \([1,N]\),
if \(p=N^{-\alpha+o(1)}\) with \(a\le\alpha\le1-a\), the maximum
cardinality of a \(B_2[g]\) subset is \(N^{a+o(1)}\) with high
probability. For \(\alpha=1/2\) the upper bound is
\(O_g(N^a\log N)\) with summably small failure probability.

**Infinite theorem.** If the independent host \(U\subset\mathbb N\)
has inclusion probabilities \(p_n=n^{-1/2+o(1)}\), almost surely
**every** \(B_2[g]\) subset \(A\subset U\) satisfies
\(A(X)=O_g(X^a\log X)\), and there exists a single infinite
\(B_2[g]\) subset of the same host with
\(A(X)\gg_g X^a/\log X\) for all sufficiently large \(X\).
In particular no adaptive deletion rule can retain
\(\sqrt X/X^{o(1)}\) points in every large prefix with a fixed
representation cap. The same power exponent holds for ordered cap
\(R\ge2\), using \(g=\lfloor R/2\rfloor\):
distinct pairs each use two ordered slots (upper bound), and a
\(B_2[g]\) set fits the ordered cap (lower bound).

This is a restriction on a random source, not on unrestricted
[Erdős #40](https://www.erdosproblems.com/40) sets. For \(g=1\)
the exponent plateau is already in
[Kohayakawa–Lee–Rödl–Samotij](https://www.math.tau.ac.il/~samotij/papers/Sidon.pdf);
see also the [infinite Sidon-host work](https://doi.org/10.1137/17M1114934).
The argument here handles a bank of \(g+1\) representations and
keeps the induced-set codegree bounds through container iteration.

## The equal-sum matching hypergraph

Set \(k=g+1\). Make a simple \(2k\)-uniform hypergraph on \([1,N]\)
whose edges are unions of \(k\) unordered distinct-summand pairs
of one common sum. For any fixed sum the pairs form a matching,
so their endpoints are disjoint. A set of \(2k\) prescribed endpoints
determines the common sum (total of the endpoints divided by \(k\));
at that sum the matching is unique. No overcount enters the edge
identity below. Every \(B_2[g]\) set is independent. We impose
diagonals only in the lower construction.

For an induced vertex set \(U_0\) of size \(m\), write \(r_s\) for
its number of distinct-summand pairs of sum \(s\). Then
\[
 e({\cal H}[U_0])=\sum_s\binom{r_s}{k}
           \gg_k \frac{m^{2k}}{N^{k-1}}\qquad(m\gg_k\sqrt N).
 \tag{1}
\]
There are at most \(2N\) possible sums and total pair count
\(\binom m2\). Sums below half the mean can absorb only half
that total; on the remaining sums \(\binom{r_s}{k}\gg_k r_s^k\),
and Hölder gives (1).

The maximum induced \(j\)-codegree, for \(2\le j\le2k\), obeys
\[
            \Delta_j({\cal H}[U_0])
            \ll_k m^{k-\lceil j/2\rceil}. \tag{2}
\]
Decide first which prescribed vertices belong to the same pair;
if there are \(t\) such fully prescribed pairs, \(t\ge1\), they
fix the sum. Partners of all other prescribed vertices are then
forced, and the at most \(k-j+t\) unprescribed pairs each cost at
most \(m\) choices. If \(t=0\), choose the partner of one prescribed
vertex to fix the sum at cost \(m\), and each of the \(k-j\)
entirely unprescribed pairs again costs at most \(m\).
Since \(j-1\ge\lceil j/2\rceil\) for \(j\ge2\), this also yields
(2). The point is that the bound uses the **current** \(m\),
not the original \(N\).

## Containers with a scale-independent fingerprint budget

Use the constant-edge-shrink form of
[Saxton–Thomason, Corollary 3.6](https://arxiv.org/abs/1204.6595):
for fixed uniformity, if all ratios
\(\Delta_j/(d_{\rm av}\tau^{j-1})\), \(2\le j\le2k\), are
sufficiently small constants and \(\tau\) is sufficiently small,
the independent sets fit in a family of subsets spanning at most
half the current edges, with log family size
\(O_k(m\tau\log(1/\tau))\).
The maximum-codegree condition bounds their co-degree function
term by term.

Here \(a=(k-1)/(2k-1)\). Whenever \(m\ge C_kN^{2a}\), take
\[
                   \tau=K_k N^a/m .
\]
Equations (1)–(2) give
\[
 \frac{\Delta_j}{d_{\rm av}\tau^{j-1}}
 \ll_k K_k^{-(j-1)}
       m^{\lfloor j/2\rfloor-k}N^{a(2k-j)}
 \ll_k K_k^{-(j-1)}.
\]
For even \(j=2h\) the size factor is
\((N^{2a}/m)^{k-h}\); for odd \(j=2h+1\) it is that factor
times \(N^{-a}\). The threshold also ensures \(\tau=o(1)\)
and \(m\gg_k\sqrt N\), including \(k=2\).
Choose \(K_k\) large. Each application costs logarithmic family
size \(O_k(N^a\log N)\) because \(m\tau=K_k N^a\)
does not grow as the current set shrinks.
Repeat at most \(O_k(\log N)\) times (the edge count halves at
every nonterminal step, and (1) guarantees positive degree at a
nonterminal set). This produces a deterministic family of at most
\[
        \exp(O_k(N^a\log^2 N))
\]
containers, each of size \(O_k(N^{2a})\), covering all
\(B_2[g]\) sets. No assumption that a chosen subset is independent
of the random host is involved.

For \(\alpha\ge a\), a container meets the random host in
expected size at most \(N^{2a-\alpha+o(1)}\le N^{a+o(1)}\).
A Chernoff bound and union over the containers rule out
any \(N^{a+\epsilon}\)-point \(B_2[g]\) subset with high
probability for every fixed \(\epsilon>0\). At \(\alpha=1/2\)
the mean has a fixed power gap below \(N^a\), so a threshold
\(C_k N^a\log N\), for sufficiently large fixed \(C_k\),
has failure probability at most \(\exp(-c_k N^a\log^2 N)\).

## Lower constructions, including one coherent infinite subset

For the finite lower bound when \(\alpha\le1-a\), thin the
host independently to marginal \(q=N^{a-1-\epsilon}\) for
fixed \(0<\epsilon<a\). It has \(\asymp Nq\) elements with
high probability. The expected number of \(k\)-representation
configurations with no diagonal is \(O_k(N^{k+1}q^{2k})\).
Those with a diagonal have one fewer free parameter and one
fewer vertex, so their expected number is \(O_k(N^kq^{2k-1})\).
Both are \(o(Nq)\). Delete the greatest element of every
forbidden configuration. Markov and Chernoff then give
\(N^{a-\epsilon+o(1)}\) members with high probability.
This proves the power plateau (and allows the endpoints by
choosing each fixed \(\epsilon\) before taking \(N\to\infty\)).

For the infinite upper bound use the just-proved finite upper
bound on the dyadic shells \([N,2N)\), shifting each shell to
an interval of length \(N\).
The probabilities there are bounded above by \(N^{-1/2+o(1)}\)
uniformly; couple with a homogeneous majorant. The \(\alpha=1/2\)
failure probabilities are summable. Sum the dyadic bounds; the
geometric power leaves \(O_g(X^a\log X)\) for every subset at
once.

For one infinite lower construction, discard a finite prefix
and thin to the independent probabilities
\(q_j=j^{a-1}/\log(2j)\), eventually below the host probabilities.
If \(\lambda_s=\sum_{i<s-i}q_iq_{s-i}\), a midpoint split gives
\(\lambda_s\ll s^{2a-1}/\log^2(2s)\).
The expected number of forbidden \(k\)-matchings with sum at
most \(2X\) is at most
\(\sum_{s\le2X}\lambda_s^k/k!\ll_k X^a/\log^{2k}X\).
Configurations using the diagonal have total expected count
\(O_k(1)\) over all \(s\), since
\(q_{s/2}\lambda_s^{k-1}\ll_k
1/(s\log^{2k-1}(2s))\) for even \(s\).
Use one global deletion rule: delete the greatest member of
every such configuration. If it deletes a point \(\le X\), all
points of the corresponding configuration were \(\le X\), so it
was in the count for sums \(\le2X\). No late configuration can
undo a smaller point outside this budget.
Markov at powers of two gives \(O(X^a/\log^2 X)\) total deletions
up to \(X\) eventually, almost surely, because \(2k-2>1\).
Chernoff gives \(\gg X^a/\log X\) selected points originally.
The surviving infinite subset satisfies the promised bound on
all large prefixes by monotonicity. The joint law of the host
and thinning gives this almost surely, hence almost every host
admits such a subset.

## Finite replay

Exhaustive subsets of \([1,12]\), caps \(g=1,2,3\).
The replay checks that a fixed endpoint set cannot represent two
different configurations of \(k\) equal-sum pairs, including the
possibility of one diagonal, and checks the greatest-element
deletion rule (12,288 sets, 51,504 configurations).
The hypergraph and probability bounds are independent of this test.

~~~javascript
let sets=0,matchings=0;
const N=12;
for(const k of [2,3,4])for(let mask=0;mask<(1<<N);mask++){
 const A=Array.from({length:N},(_,i)=>i+1).filter(x=>mask>>(x-1)&1);
 const buckets=Array.from({length:2*N+1},()=>[]);
 for(const x of A)for(const y of A)if(x<=y)buckets[x+y].push([x,y]);
 const M=new Set(),remove=new Set();
 function go(E,i,r,bits,max){
  if(r===0){if(M.has(bits))throw Error("two common-sum decompositions");M.add(bits);remove.add(max);return;}
  for(let j=i;j<=E.length-r;j++){
   const [x,y]=E[j];go(E,j+1,r-1,bits|(1<<(x-1))|(1<<(y-1)),Math.max(max,y));
  }
 }
 for(const E of buckets)go(E,0,k,0,0);
 const B=A.filter(x=>!remove.has(x));
 const R=Array(2*N+1).fill(0);
 for(const x of B)for(const y of B)if(x<=y&&++R[x+y]>=k)throw Error("survival");
 sets++;matchings+=M.size;
}
console.log({sets,matchings});
~~~
