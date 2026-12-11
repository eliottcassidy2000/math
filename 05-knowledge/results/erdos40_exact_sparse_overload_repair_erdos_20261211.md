---
status: PROVED
scope: Exact sparse-overload repair cost in a square-root random host, plus one coherent infinite repair; not a proof of unrestricted Erdős 40
date: 2026-12-11
---

# The one-deletion-per-overloaded-sum regime

Include diagonal representations and count unordered pairs. For finite
\(U\subseteq[N]\) let \(D_g(U)\) be the minimum number of deletions
leaving at most \(g\) representations per sum. Put \(k=g+1\), and
suppose \(k/(\log N/\log\log N)\to\gamma\in(1/2,1)\).

**Exact finite law.** In the independent host with \(p=\sigma/\sqrt N\),
\(\sigma>0\) fixed, let \(\lambda=\sigma^2/2\). Then in probability
\[
 \frac{D_g(U)}{\,2N e^{-\lambda}\lambda^k/((k+1)k!)\,}\longrightarrow1.
\]
The same holds in the uniform exact-quota host
\(|U|=\lfloor\sigma\sqrt N\rfloor\). Thus the optimal cost is
\(N^{1-\gamma+o(1)}\), with an explicit prefactor, not merely an
alteration upper bound.

**Coherent upper bound.** In the infinite independent host with
\(p_n=\min(1,\sigma/\sqrt n)\), and also in the independent-block model
with exactly one uniform choice in each \([j^2,(j+1)^2)\), almost surely
there is one subset retaining \(1-o(1)\) of the host in every large
prefix and having maximal representation count through \(2X\) at most
\((1/2+o(1))\log X/\log\log X\).
The previous [growing-cap bound](https://github.com/eliottcassidy2000/math/commit/8cb0380faaf585dee6ce1d1ff30a2b8380e1d9ad)
showed the order of the cap needed to retain a fixed fraction.
This improves its upper constant and gives the exact finite edit cost
above the half threshold. Neither a matching lower constant at the
adaptive threshold nor [unrestricted Erdős #40](https://www.erdosproblems.com/40)
is settled here. For a related alteration argument in a different
host, see [the combinatorial large-sieve paper, Proposition 2.4](https://arxiv.org/abs/2606.17487),
which treats subsets of the squares and bounds sum and difference
multiplicities. The finite claim here is a matching lower bound on
edits to an already sampled host.

## Alternating paths control overlap across sums

A witness for \(s\) is a choice of \(k\) distinct-element
pairs summing to \(s\). Its \(2k\) endpoints are distinct.
If two witnesses have different sums \(s,t\), their union has maximum
degree two and cannot contain a cycle. A cycle would alternate
the involutions \(x\mapsto s-x\) and \(x\mapsto t-x\);
two steps translate by \(t-s\), and a nonzero translation cannot have
a finite orbit in the integers. In particular if they share \(j\)
vertices, their union has \(4k-j\) vertices, \(2k\) edges,
and \(2k-j\) path components.

Let \(C\) count ordered present witness pairs at different sums with
at least one shared vertex. Order the \(k\) pairs of each witness and
order the two endpoints of every pair. For a given \(j\) specify the
partial bijection of the two endpoint lists at the shared vertices,
in at most \((2k)^{2j}\) ways. Given the sums, each path has just
one free vertex; then all the other labels are forced. The number of
ordered labelings is at most \(N^{2k-j}\). Each actual ordered witness
pair has \((2^k k!)^2\) list orderings. Since its inclusion probability
is \(p^{4k-j}\), summing and dropping the harmless \(2^{2k}\) gives
\[
 {\bf E}C
 \le \frac{4 N^2 \sigma^{4k}}{(k!)^2}
           \sum_{j=1}^{2k}
              \left(\frac{(2k)^2}{\sigma\sqrt N}\right)^j
 =N^{3/2-2\gamma+o(1)} .
 \tag{1}
\]
The same count works with product upper bounds on joint inclusion.
Loops from diagonals are excluded here and treated separately.

## How many sums are overloaded?

Let \(R_s\) be the number of distinct-element pairs in the host at
sum \(s\). It is exactly binomial \(\operatorname{Bin}(m_s,p^2)\),
where \(m_s=\tfrac12\min(s-1,2N+1-s)+O(1)\).
Let \(B=\sum_s{\bf 1}_{\{R_s\ge k\}}\) and \(\mu={\bf E}B\).
The ratio of successive binomial masses above \(k\) is \(O_\sigma(1/k)\)
uniformly, by the explicit binomial ratio. For \(m_s\ge N/4\),
the mass at \(k\) is uniformly
\((1+o(1))e^{-m_sp^2}(m_sp^2)^k/k!\), by expanding the
falling factorial and \((1-p^2)^{m_s-k}\).
Outside that range the factorial-moment bound contributes at most
\(O(N(\lambda/2)^k/k!)\), negligible relative to the expression below.
On the central range, sum the elementary triangular envelope:
\[
 \mu\sim\frac{2N\lambda^k}{k!}\int_0^1 e^{-\lambda u}u^k\,du
     \sim\frac{2Ne^{-\lambda}\lambda^k}{(k+1)k!}
     =N^{1-\gamma+o(1)}.
 \tag{2}
\]
For large \(k\), the integrand in the Riemann sum is monotone;
the absolute error in the integral is \(O_\sigma(1/N)\).
The final equivalence uses concentration of the density
\((k+1)u^k\) at \(u=1\). Shifting \(m_s\) by the
\(O(1)\) rounding error only costs a relative \(O_\sigma(k/N)\)
on the central range.

For \(s\ne t\), by the [van den Berg–Kesten inequality](https://ir.cwi.nl/pub/16873),
the probability of disjointly witnessing both increasing events
\(\{R_s\ge k\}\), \(\{R_t\ge k\}\) is at most the product
of their probabilities. If both events hold but cannot be witnessed
disjointly, they have at least one intersecting witness pair.
Consequently \(\operatorname{Var}B\le\mu+{\bf E}C\).
Since \(1/2<\gamma<1\), (1) is \(o(\mu)\) and \(\mu\to\infty\).
Hence \(B=(1+o_{\Pr}(1))\mu\) and \(C=o_{\Pr}(\mu)\).

## From overloaded sums to actual edits

Pick a witness for each of the \(B\) sums, and draw one edge between
picked witnesses whenever their supports meet. The graph has at most
\(C\) edges. Deleting at most one vertex of this graph per edge
leaves at least \(B-C\) pairwise vertex-disjoint witnesses.
Any repair of the original host must hit each, so
\(D_g\ge B-C\), even when diagonals are allowed.

For an upper bound, visit every sum and delete a point from a present
representation whenever that sum is still above cap. Deletions can
only reduce other counts, so the total cost is at most the sum of the
original positive excesses. For sums with \(R_s\ge k\), the expected
off-diagonal excess beyond the first is \(O(\mu/k)\), by the same
uniform mass ratio. Adding the diagonal costs at most its indicator
times \({\bf 1}_{\{R_s\ge k-1\}}\). The diagonal point and
the off-diagonal matching have disjoint supports. Its total expected
extra cost is at most \(2Np\,\lambda^{k-1}/(k-1)!\), which is
\(O_\sigma(k^2\mu/\sqrt N)\). These two extra costs are \(o_{\Pr}(\mu)\).
This proves the finite formula.

For exact quotas, couple using independent uniform marks on \([N]\).
Keep the \(\lfloor\sigma\sqrt N\rfloor\) smallest marks and sandwich
this sample, with high probability, between Bernoulli hosts at
\(p_\pm=p(1\pm N^{-1/8})\) by binomial concentration.
\(D_g\) is monotone under inclusion, and the argument above is
uniform for \(\sigma\) in any compact subset of \((0,\infty)\).
The two prefactors have ratio \(1+o(1)\), since \(kN^{-1/8}=o(1)\).

## One infinite repair at the half threshold

In either infinite host we have joint inclusion bounded by the
product of weights \(w_n=D/\sqrt n\) with a fixed \(D\);
in the block model any repeated block makes joint inclusion zero,
and distinct blocks are independent. Therefore the expected number
of \(j\)-pair witnesses at any single sum \(s\) is bounded by
\(\Lambda^j/j!\), with
\(\Lambda=\sup_s\sum_{n<s-n}w_nw_{s-n}<\infty\).
For large \(s\) set
\[
 j(s)=\left\lceil
 \left(\frac12+\frac{4\log\log\log s}{\log\log s}\right)
       \frac{\log s}{\log\log s}\right\rceil,
\]
and assign any positive integers at the finitely many small \(s\).
Delete the largest endpoint of every present \(j(s)\)-pair witness
in the original host. Afterwards the off-diagonal count is at most
\(j(s)-1\), hence the count including the diagonal is at most \(j(s)\).
By Stirling or \(j!\ge(j/e)^j\),
\(\Lambda^{j(s)}/j(s)!\ll s^{-1/2}(\log s)^{-10}\):
indeed \(j(s)\log(j(s)/(e\Lambda))\) exceeds
\(\tfrac12\log s+2\log s\,\log\log\log s/\log\log s\) eventually.
A deletion at most \(X\) comes from a witness entirely within \(X\),
with sum at most \(2X\). Thus the expected number of deletions
in the prefix is \(O(1+\sqrt X/(\log X)^{10})\).
Dyadic Markov and Borel–Cantelli bound it by
\(O(\sqrt X/(\log X)^2)\) almost surely, including intermediate
prefixes by monotonicity. Both host sizes are \(\asymp\sqrt X\)
eventually (dyadic Chernoff in the independent model; exact quotas
in the other). This is a single subset. Finally
\(\max_{s\le2X}j(s)\le(1/2+o(1))\log X/\log\log X\), by the
eventual monotonicity of \(\log s/\log\log s\) and the vanishing
relative correction.

## Exact checks

The replay checks the forest and component ledger on 61,863
different-sum witness pairs in \([15]\), including 57,143 with
overlap, and the deterministic excess-repair bound on 12,288
subset/cap pairs.

~~~javascript
let pairs=0,overlapping=0,tests=0;const N=15;
for(const k of [2,3,4]){
 let W=[];
 for(let s=3;s<2*N;s++){
  const E=[];for(let x=1;x<s-x;x++)if(s-x<=N)E.push([x,s-x]);
  const rec=(j,L)=>{if(L.length===k){W.push({s,L,v:new Set(L.flat())});return;}
     for(let i=j;i<=E.length-(k-L.length);i++)rec(i+1,[...L,E[i]]);};
  rec(0,[]);
 }
 for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++){
   const a=W[i],b=W[j];if(a.s===b.s)continue;
   const h=[...a.v].filter(x=>b.v.has(x)).length;
   const p=Array.from({length:N+1},(_,i)=>i);
   const root=x=>{while(p[x]!==x)x=p[x];return x;};
   for(const [u,v] of [...a.L,...b.L]){
    const x=root(u),y=root(v);if(x===y)throw Error("alternating cycle");p[x]=y;
   }
   if(new Set([...a.v,...b.v].map(root)).size!==2*k-h)throw Error("component count");
   pairs++;if(h)overlapping++;
 }
 for(let mask=0;mask<1<<12;mask++){
  const v=Array.from({length:12},(_,i)=>i+1).filter(x=>mask>>(x-1)&1);
  const R=Array.from({length:25},()=>[]);for(const x of v)for(const y of v)if(x<=y)R[x+y].push([x,y]);
  let removed=new Set(),surplus=0;
  for(const P of R){surplus+=Math.max(0,P.length-k+1);
   let Q=P.filter(e=>e.every(x=>!removed.has(x)));
   while(Q.length>=k){removed.add(Q.at(-1)[1]);Q=Q.filter(e=>e.every(x=>!removed.has(x)));}
  }
  if(removed.size>surplus||R.some(P=>P.filter(e=>e.every(x=>!removed.has(x))).length>=k))throw Error("repair");
  tests++;
 }
}
console.log({pairs,overlapping,tests});
~~~
