---
status: PROVED
scope: Bounded collateral from deleting rare logarithmic peaks; Erdős 66 remains open
date: 2026-12-11
---

# Cut the rare logarithmic peaks with bounded collateral loss

Let \(A\subset\mathbb N\) be the critical independent seed with
\(p_j=\min(1,\sqrt{2\log j/(\pi j)})\) for \(j\ge2\); the first site has
arbitrary probability. Let \(R(t)\) count unordered distinct two-sums
of \(A\). Put \(I(u)=1-u+u\log u\) and let \(x_-,x_+\) be the two roots
of \(I(u)=1/2\), approximately \(0.186682309\) and \(2.155535204\).

**Theorem.** Fix \(x_+<v<e\). At each peak
\(m\) with \(R(m)>\lfloor v\log m\rfloor\), select **any**
\(R(m)-\lfloor v\log m\rfloor\) of its original pairs and delete their
larger endpoints, taking the union \(D\) of all chosen deletions. Then
almost surely, simultaneously for all such selection rules,
\[
 R_{A\setminus D}(t)=\min(R(t),\lfloor v\log t\rfloor)-O(1)
 \qquad(t\to\infty),
\]
where the nonnegative loss is uniformly bounded, independent of the
selections. For every \(\epsilon>0\), \(|D\cap[1,X]|=O(X^{1-I(v)+\epsilon})\)
almost surely.

Together with the [sparse low-target repair](https://github.com/eliottcassidy2000/math/blob/b8b7b287ecc4b7db7c60854810c3522cde4ae2ea/05-knowledge/results/erdos66_sparse_deficit_repair_logarithmic_floor_erdos_20261211.md),
for any fixed \(0<u<x_-\) and \(x_+<v<e\) this gives a dependent basis with
\[
 R_{\rm new}(t)
 =\min\{\max\{R(t),\lfloor u\log t\rfloor\},\lfloor v\log t\rfloor\}
 +o(\log t)
\]
uniformly over all sufficiently large \(t\). Its dyadic normalized
minima and maxima converge to \(u,v\), rather than \(0,e\).
The ordered constants are twice these (at most one diagonal term).
This narrows, but does not close, the oscillation in the
[deterministic problem](https://conjectures.io/problems/erdos66-erdos-66).

## Positive exponential bound for arbitrarily spaced marked peaks

Let \(\beta=I(v)\), so \(1/2<\beta<1\). For \(r\) distinct peaks
\(m_1,\ldots,m_r\) and a fixed-size set of forced occupied sites \(F\),
\[
 \Pr(m_i\text{ all peaks},F\subset A)
 \ll_{r,|F|,v}\prod_i m_i^{-\beta}\prod_{j\in F}p_j. \tag{1}
\]
To see this, use Markov for \(v^{\sum R(m_i)}\); the mean of each
matching is \(\log m_i+O(1)\) by the
[critical mean calculation](https://github.com/eliottcassidy2000/math/commit/77037bb5eace4367b27bb16955209dbf4a5e6109).
Condition on \(F\) and delete from the exponential all terms involving
an endpoint in \(F\) or at most a constant \(K=K(r,v)\); the deterministic
cost is at most \(v^{r(|F|+K)}\). The remaining graph is a simple union
of \(r\) matchings and has degree at most \(r\). Write \(w=v-1\).
The positive expansion of \(\mathbb E\prod_{ab}(1+wX_aX_b)\),
by splitting an edge selection into its connected components, is at
most
\[
 \exp\left(\sum_{C\ne\varnothing:\,C\ {\rm connected}}
              w^{|C|}\prod_{a\in V(C)}p_a\right).
\]
Indeed the sum over unordered collections of components can be enlarged
to all collections, including incompatible ones, since all terms are
nonnegative. The singleton sum equals at most \(w\sum_i\lambda_{m_i}\).
For connected sets with at least two edges, root at an adjacent pair.
For fixed \(r\) there are at most \(D_r^k\) connected \(k\)-edge sets
containing that pair (e.g. use a depth-first walk on the edge line graph).
They include at least \(\max(0,\lceil 2k/r\rceil-3)\) vertices in
addition to the initial three. Take \(K\) large so the remaining \(p_a\)
are sufficiently small; summing over \(k\ge2\) costs at most a
constant times the rooted triple's probability. The sum of triple
probabilities for any two different matchings, including unequal
target sizes, is uniformly bounded by
\[
 \sum_a p_a p_{m-a}p_{n-a}
 \le (\sum_a p_a p_{m-a}^2)^{1/2}(\sum_a p_a p_{n-a}^2)^{1/2}
 \ll 1 .
\]
For the last bound split at the matching midpoint, using
\(\sum_{a\le L}p_a^2\ll\log^2(2L)\).
Thus the conditional exponential is at most
\(\exp((v-1)\sum \log m_i+O(1))\). A peak has \(R(m)>v\log m\);
Markov divides by \(\exp(v\log v\sum\log m_i)\), giving (1).

## All collateral witnesses at a target

A damaged pair at \(t\) has endpoints \((a,b)=(t-b,b)\), where \(b\)
was deleted as the larger endpoint of some original pair \((c,b)\)
at a peak \(m=b+c\), \(1\le c<b<t\). Consider only collateral witnesses
\(m\ne t\). Each triple \((a,b,c)\) consists of distinct occupied sites:
\(a=b\) and \(b=c\) are excluded, and \(a=c\) would give \(m=t\).
In a collection take at most one witness per unordered \(t\)-pair.
Thus the \(a,b\) sites of different witnesses cannot overlap.
For every large \(t\), such a collection has bounded size almost surely.
Prove this by separately controlling two possible crowding mechanisms.

**A shared peak label \(m\).** For fixed \(t,m\), each site occurs in at
most three possible triples (once in each role), since \(a=t-b,\ c=m-b\).
Thus from sufficiently many triples one can select any fixed \(k\)
with disjoint sites. Ignoring the peak requirement, the union probability
of \(k\) disjoint occupied triples is at most
\[
 \left(\sum_b p_b p_{t-b}p_{m-b}\right)^k
 \ll \left(t^{-1/2}\log^{5/2}(2t)\right)^k .
\]
Here \(m\le2t\): for \(b\le t/2\) pull out \(p_{t-b}\) and sum the
\(m\)-matching, and otherwise pull out \(p_b\) and use Cauchy–Schwarz
on the remaining two factors. Union over \(m\le2t\) and sum over \(t\)
with \(k>4\). Hence each peak label occurs only a bounded number of
times at each sufficiently large \(t\), uniformly in \(m\).

**A shared partner \(c\).** For fixed \(c,t\), distinct \(t\)-pairs have
distinct \(b\) and \(m=b+c\). They already use disjoint \(a,b\)
sites, all different from \(c\). For \(k\) pairs, (1) with the
\(2k+1\) forced sites gives an upper bound
\[
 C_k\left(\sum_{1\le b<t}(b+c)^{-\beta}p_b p_{t-b}\right)^k
 \ll \left(t^{-1/2}\sqrt{\log(2t)}\right)^k ,
\]
uniform in \(1\le c<t\). For \(b\le t/2\) use
\(\sum b^{-\beta}p_b<\infty\); for \(b>t/2\) use
\(t^{-\beta}\sum p_b p_{t-b}\ll t^{-\beta}\log(2t)\).
Again \(k>4\) makes the union bound over \(c\) summable in \(t\).

Now a large witness collection must contain an arbitrarily large
fixed number of disjoint triples with distinct peak labels by greedy
selection: a site occurs at most once across the \(a,b\) roles and a
bounded number across the \(c\) role, and a label occurs only a bounded
number of times. For a disjoint, distinct-label \(k\)-tuple, apply (1)
to the \(3k\) sites and the peak labels. Its total union bound is at most
\(C_k W(t)^k\), where
\[
 W(t)=\sum_{1\le c<b<t}(b+c)^{-\beta}p_c p_b p_{t-b}
 \ll t^{1/2-\beta}\log^{3/2}(2t).
\]
Indeed \(\sum_{c<b}p_c\ll\sqrt{b\log(2b)}\); summing the resulting
\(b^{-\beta}(t-b)^{-1/2}\) costs \(O(t^{1/2-\beta})\) because \(\beta<1\).
Take \(k(\beta-1/2)>1\). Borel–Cantelli proves the asserted universal
bound for collateral witnesses, regardless of the choices or whether
a deleted site has several source labels.

At \(t\) the local selections destroy exactly its excess number of
original pairs by distinct larger endpoints. Every further destroyed
pair has a witness with source \(m\ne t\), so there are only \(O(1)\)
further losses. For the size of \(D\), use (1) and dyadic Markov to
bound peak counts up to \(2X\) by \(O(X^{1-\beta+\epsilon/2})\) for
each fixed \(\epsilon>0\); every deletion \(b\le X\) has \(m\le2X\).
Almost surely \(R(m)=O(\log m)\) uniformly by the known independent
extremes (or a one-matching Chernoff bound). This gives the stated size.

## Joining both alterations

Carry out the deletion pass first. In the low-target repair use
anchors from \(A\setminus D\), exclude candidate new sites in **all of**
\(A\), and use the deficit relative to the original \(R\).
The anchor pool still has \(\gg\sqrt{L\log L}\) sites, because
\(D(L)=o(\sqrt L)\). Excluding points of the original \(A\) costs
at most the original low-target count, just as in the previous proof.
All other eligibility bounds are unchanged. Its collateral upper bounds
continue to hold because old sites used in any new pair form a subset
of \(A\), and labels are the same original deficits. At low labels,
bounded deletion loss can leave a bounded deficit, absorbed in the
uniform error. At peaks, only collateral additions are possible.
Known independent block extrema \(0,e\) give the claimed block limits.
No step asserts a fixed asymptotic constant for the final basis.

## Finite bookkeeping replay

Exhaustive toy cap two, all subsets of \([1,12]\), at 94,208 target/seed
pairs. The check separates chosen local destruction from losses that
must have a different source. The probabilistic bounds above do not
depend on this replay.

~~~javascript
let checks=0, collateral=0, direct=0;
for(let mask=0;mask<4096;mask++){
  const A=new Set(Array.from({length:12},(_,i)=>i+1).filter(i=>mask>>(i-1)&1));
  const D=new Map(), local=new Map();
  const reps=(S,t)=>[...S].filter(x=>x<t-x&&S.has(t-x));
  for(let m=2;m<=24;m++){
    const L=reps(A,m), take=L.slice(0,Math.max(0,L.length-2));
    local.set(m,new Set(take.map(x=>m-x)));
    for(const x of take){
      const y=m-x;
      if(!D.has(y))D.set(y,[]);
      D.get(y).push(m);
    }
  }
  const C=new Set([...A].filter(x=>!D.has(x)));
  for(let t=2;t<=24;t++){
    const L=reps(A,t), remain=reps(C,t).length;
    let extra=0;
    for(const x of L){
      const y=t-x;
      if(local.get(t).has(y))continue;
      const a=[...(D.get(x)||[]),...(D.get(y)||[])];
      if(a.includes(t))throw Error("missing direct witness");
      if(a.length)extra++;
    }
    if(remain!==Math.min(L.length,2)-extra)throw Error("decomposition");
    checks++;collateral+=extra;direct+=local.get(t).size;
  }
}
console.log({checks,collateral,direct});
~~~

The output is 94,208 checks, 11,687 collateral losses and 3,988 direct
losses summed across the finite replay.
