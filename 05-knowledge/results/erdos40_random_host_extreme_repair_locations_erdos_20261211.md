---
status: PROVED
scope: Lattice extreme-value and repair-location laws for square-root random hosts; unrestricted Erdős 40 remains open
date: 2026-12-11
---

# Where the highest additive overloads occur

In the independent \(p=\sigma/\sqrt N\) host, \(\sigma>0\) fixed,
write \(\lambda=\sigma^2/2\). An overload at level \(k\) is a sum
with at least \(k\) unordered representations in the host. Take
\(k\sim\log N/\log\log N\).

**Interval.** On \([N]\), suppose
\[
 \nu_N=\frac{2N}{k+1}e^{-\lambda}\frac{\lambda^k}{k!}
 \longrightarrow\tau\in(0,\infty).
\]
Put one point at \(z=k(s-N-1)/N\) for each level-\(k\) overload.
These points converge to a Poisson point process on \(\mathbb R\)
of intensity \((\tau/2)e^{-|z|}\,dz\).

**Cyclic group.** On \(\mathbb Z/N\mathbb Z\), suppose instead
\[
 \nu_N=N e^{-\lambda}\frac{\lambda^k}{k!}\longrightarrow\tau.
\]
The level-\(k\) overloads at positions \(s/N\) converge to the
uniform Poisson point process of intensity \(\tau\) on the circle,
including along highly composite \(N\). More generally in any
finite abelian group of order \(N\), the latter normalization works
for distinct-element representations: any deterministic partition of
the sums into finitely many classes with limiting proportions
has independent Poisson counts with those proportions times \(\tau\).

The interval and cyclic statements count doubles and also hold for the
uniform sample of exactly \(\lfloor\sigma\sqrt N\rfloor\) points.
With probability tending to one at these levels, no sum exceeds \(k\);
an optimal repair to cap \(k-1\) uses exactly one deletion for each
overload, and the available endpoints for different overloads are
disjoint. In particular the maximum is \(k-1\) or \(k\) with limiting
probabilities \(e^{-\tau}\) and \(1-e^{-\tau}\). Arbitrary \(N\)
still has concentration on two consecutive integer levels as described
below. This is an extreme-value law for a host, not a solution of
[unrestricted Erdős #40](https://www.erdosproblems.com/40).

## The mean measure

Distinct-element pairs at fixed sum \(s\) form a matching with
\(m_s\) edges. Its occupancy \(R_s\) is
\(\operatorname{Bin}(m_s,p^2)\). Let \(I_s={\bf1}_{R_s\ge k}\)
and \(q_s={\bf E}I_s\). For \(m_s\gg N\) the binomial tail is
\[
 q_s=(1+o(1))e^{-m_sp^2}(m_sp^2)^k/k!,
\]
uniformly, by the binomial mass ratio \(O_\sigma(1/k)\) beyond level
\(k\) and the falling factorial expansion. For all \(m_s\) the
factorial moment bounds \(q_s\le (m_sp^2)^k/k!\).

On the interval \(m_s=(N-|s-N-1|)/2+O(1)\).
On a fixed bounded \(z\)-window,
\((m_sp^2/\lambda)^k=(1-|z|/k+O(1/N))^k\to e^{-|z|}\),
and the mesh of \(z\) is \(k/N\). This gives the stated limiting
mean measure on compact sets. The tails are tight because
\((1-v)^k\le e^{-kv}\) for \(0\le v\le1\), allowing an \(O(1)\)
adjustment to \(m_s\) and summing the resulting geometric tails.
The total mean is asymptotic to the normalization, also when
\(\nu_N\) is not bounded, as in the earlier
[exact edit-cost note](https://github.com/eliottcassidy2000/math/commit/f48eb2af092af88a8205666771f91178a0ee6947).

For a finite abelian group, put \(d=|\ker(x\mapsto2x)|\).
There are \(N/d\) sums with \(d\) fixed points of \(x\mapsto s-x\)
and all other sums have none. Thus \(m_s\) is \((N-d)/2\) on
the former and \(N/2\) on the latter. If \(d\le\sqrt N\), all
means have relative error \(o(1)\) from the common value
\(b=e^{-\lambda}\lambda^k/k!\) uniformly. If \(d>\sqrt N\),
there are fewer than \(\sqrt N\) exceptional sums, each contributing
at most a fixed multiple of \(b\). In either case the total
variation norm of the deterministic mean measure minus
\(b\) times counting measure is \(o(Nb)\). The exceptional
sums need no assumption on where their labels are placed.

## Why cyclic wraparound does not create a new cluster

As before, consider two different-sum witnesses with \(k\) pairs
each and \(j\) shared vertices. Their union has \(4k-j\)
vertices and \(2k\) edges. For sums in the integer interval it is
a forest, since two alternating steps translate by a nonzero amount.
In a group it may contain cycles, but every cycle is alternating
and has at least four vertices, all shared. Thus the number \(c\)
of cycles is zero for \(j<4\) and at most \(j/4\) otherwise.
The union has \(2k-j+c\) connected components, and each has
only one free group label: every edge forces the other endpoint.
Even cyclic components cost at most one free label.

Let \(C\) count ordered present witness pairs for distinct sums
having a shared vertex. The same endpoint-list count as in the
edit-cost proof gives at most \((2k)^{2j}\) partial bijections for
the overlap. Retain the factor \((2^k k!)^2\) in the list
multiplicity. For \(k=O(\log N)\), the contribution of \(j=1,2,3\)
is at most
\[
 O_\sigma(k^2/\sqrt N)\bigl(N\lambda^k/k!\bigr)^2 .
\]
For \(j\ge4\) each summand has the extra ratio
\(((2k)^2/(\sigma N^{1/4}))^j\), by the bound \(c\le j/4\).
Their sum is \(O_\sigma(k^8/N)\), smaller than \(k^2/\sqrt N\).
These bounds hold for all finite abelian groups and for integer
intervals (where the cycle count is zero). In particular, if
\(\mu=\sum_s q_s\) and \(k\sim\log N/\log\log N\), in either
geometry
\[
 {\bf E}C=O_\sigma(k^4\mu^2/\sqrt N),
 \tag{1}
\]
using the factor \(k+1\) in the interval mean and not needing it
for the group. This tends to zero when \(\mu\) stays bounded.

By [van den Berg–Kesten](https://ir.cwi.nl/pub/16873), the probability
that two overload events occur with disjoint witnesses is at most
the product of their probabilities. If both events occur and do
not have such witnesses, at least one intersecting witness pair
is present. Therefore
\[
 \sum_{s<t}\operatorname{Cov}(I_s,I_t)\le {\bf E}C.
 \tag{2}
\]
The indicators have nonnegative covariances by positive association
of increasing events in the product host.

## From the mean measure to the process

Here is a direct Laplace argument. For any \(0\le a_s\le1\), enumerate
the sums in any order and set \(H_s=1-a_s I_s\). One can couple the
unconditional host with the host conditioned on \(I_s=1\) so that
the latter contains the former. To see this, expose both with shared
independent uniforms, coordinate by coordinate. Given a feasible
conditional prefix, satisfaction of the increasing event is at
least as probable when the next bit is one as when it is zero.
So the conditional one-bit probability is at least \(p\).
For the remaining indices, the decrease in \(\prod_{t>s}H_t\)
under this coupling is at most the sum of the weighted changes
\(\sum_{t>s} a_t(I_t^{\mathrm{cond}}-I_t)\). Thus
\[
 0\le\operatorname{Cov}\bigl(H_s,\prod_{t>s}H_t\bigr)
 \le \sum_{t>s}a_sa_t\operatorname{Cov}(I_s,I_t).
\]
Telescoping the product and applying (2) gives
\(\left|{\bf E}\prod_s H_s-\prod_s(1-a_s q_s)\right|
 \le{\bf E}C\).
With \(a_s=1-e^{-f(z_s)}\) for a nonnegative test function, (1)
removes the difference, and \(\max_s q_s=o(1)\) and the mean-measure
limit turn the independent product into the Poisson Laplace functional.
The same proof uses piecewise constant test functions for arbitrary
group partitions, yielding the stated independent counts.

Doubles change the overload process with probability \(o(1)\) on
the interval or cyclic group. At a sum there are at most two possible
diagonal vertices, independent of its off-diagonal pair count.
The union-bound expectation of discrepancies is at most
\[
 O_\sigma\!\left(Np\,\frac{\lambda^{k-1}}{(k-1)!}
          +Np^2\,\frac{\lambda^{k-2}}{(k-2)!}\right)=o(1)
\]
for bounded \(\nu_N\). To cover the uniform quota use a common random
ordering via uniform marks and sandwich it between independent
hosts with probabilities \(p(1\pm N^{-1/8})\). Both limiting mean
measures are unchanged since \(kN^{-1/8}=o(1)\); the Laplace
functionals are ordered by inclusion. The same sandwich applies
to the scalar maximum and to the min-deletion cost, both monotone
under host inclusion.

## Two levels and exactly one repair per overload

Successive mean normalizations have ratio
\((1+o(1))\lambda/(k+1)\) near the extreme scale. At a level
with bounded positive \(\nu_N\) this implies no overload at \(k+1\)
with high probability. At \(k-1\) the mean diverges, and
\(\operatorname{Var}(\sum_s I_s)\le\mu+{\bf E}C=o(\mu^2)\)
by (1), giving at least one overload. The quoted maximum probabilities
follow. For a description without a convergent subsequence, let
\(b_N\) be the largest level \(b\) whose corresponding
normalization is at least \(\sqrt b\). Stirling gives
\(b_N\sim\log N/\log\log N\). The mean at \(b_N\) diverges, and
the mean at \(b_N+2\) is \(O(1/\sqrt{b_N})\); the same variance and
diagonal estimates give concentration on \(b_N,b_N+1\).

At bounded positive \(\nu_N\), the probability of any
different-sum witness overlap is \(o(1)\) by (1).
Together with the diagonal and \(k+1\) bounds, each overloaded
sum has exactly one \(k\)-pair witness and these witnesses have
disjoint vertex sets. At least one deletion from each is necessary,
and any such choices suffice. For the quota model the bad overlap,
over-level, or diagonal events are increasing (a diagonal vertex
coexisting with at least \(k-2\) off-diagonal pairs suffices);
bound them in the upper sandwich. The repair location statement
refers to the sums, not the particular points chosen for deletion.

## A lower bound below the sparse-repair window

The same overlap bound still controls edits when the typical number
of overloaded sums is much larger than \(\sqrt N\). For
\(k\sim\gamma\log N/\log\log N\), \(0<\gamma<1/2\), the estimates
above hold with \(\mu=N^{1-\gamma+o(1)}\).
With high probability \(B=(1+o(1))\mu\) and
\(C=O(k^4\mu^2\log N/\sqrt N)\), by variance and Markov.
Picking one witness per occupied sum gives an intersection graph
with \(B\) vertices and at most \(C\) edges. Its independence number
is at least \(B^2/(B+2C)\) (random-order local minima and
Cauchy–Schwarz). Hence
\[
 D_{k-1}\gg_\sigma \frac{\sqrt N}{k^4\log N}
\]
with high probability, including exact quotas by the same sandwich.
At \(\gamma=1/2\) this argument gives \(N^{1/2-o(1)}\).
Thus the edit-cost exponent reaches \(1/2\) on the lower side,
but this still need not be a positive fraction of the host. Conversely
when \(\mu\to\infty\) and \(\mu k^4/\sqrt N\to0\), the sparse-repair
proof gives \(D_{k-1}\sim\mu\) in probability; its condition can
be used without assuming a fixed gap above \(\gamma=1/2\).
For general abelian groups in this last assertion use distinct-element
representations only; for intervals and cyclic groups the diagonal
extra cost is \(o_{\Pr}(\mu)\) by the same moment bound.

## Exact check

Eight cyclic or product groups check that even when alternating cycles
really occur (94 instances), the number of free component labels
obeys the overlap budget on 27,725 ordered-by-index comparisons.

~~~javascript
let tests=0,cycles=0,groups=0;
for(const [a,b] of [[7,1],[8,1],[9,1],[10,1],[12,1],[2,4],[3,3],[2,6]]) {
 const N=a*b,sum=(x,y)=>((x%a+y%a)%a)+a*((Math.floor(x/a)+Math.floor(y/a))%b);
 let W=[];
 for(let s=0;s<N;s++){
  const M=[];let diag=0;
  for(let x=0;x<N;x++)for(let y=x;y<N;y++)if(sum(x,y)===s){
   if(x===y)diag++;else M.push([x,y]);
  }
  if(M.length*2+diag!==N)throw Error("fiber mass");
  for(let j=0;j<M.length;j++)for(let i=0;i<j;i++)W.push({s,P:[M[i],M[j]]});
 }
 for(let j=0;j<W.length;j++)for(let i=0;i<j;i++)if(W[i].s!==W[j].s){
  const A=W[i].P.flat(),B=W[j].P.flat(),V=[...new Set([...A,...B])],h=8-V.length;
  const p=Array.from({length:N},(_,i)=>i),root=x=>{while(p[x]!==x)x=p[x];return x;};
  let c=0;
  for(const [x,y] of [...W[i].P,...W[j].P]){
    let u=root(x),v=root(y);if(u===v)c++;else p[u]=v;
  }
  if(4*c>h||new Set(V.map(root)).size!==4-h+c)throw Error("cycle budget");
  tests++;cycles+=c;
 }
 groups++;
}
console.log({groups,tests,cycles});
~~~
