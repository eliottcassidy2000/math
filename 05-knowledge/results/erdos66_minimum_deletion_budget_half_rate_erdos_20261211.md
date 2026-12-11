---
status: PROVED
scope: Sharp sparsity threshold for deletion-only repairs of a random seed; Erdős 66 remains open
date: 2026-12-11
---

# The half-rate wall is a deletion budget threshold

Let \(A\) be the critical independent seed
\(p_j=\min(1,\sqrt{2\log j/(\pi j)})\) for \(j\ge2\), with arbitrary first-site inclusion probability, and let \(R_A\) count
unordered distinct two-sums. Put \(I(v)=1-v+v\log v\), and let
\(v_*=2.1555352035\ldots\) be the larger root of \(I(v)=1/2\).
On a dyadic block \(N\le t<2N\), let \(K_N(v)\) be the least cardinality
of \(D\subset A\cap[1,2N]\) such that
\(R_{A\setminus D}(t)\le\lfloor v\log t\rfloor\) throughout the block.
The deletion may depend on the entire seed and has no locality restriction.

**Theorem.** Almost surely, as \(N\to\infty\) through powers of two:

* For \(v_*<v<e\),
  \(K_N(v)\asymp_v N^{1-I(v)}/\sqrt{\log N}\) on all sufficiently
  large blocks.
* At \(v=v_*\), for each \(\epsilon>0\),
  \[
    \frac{\sqrt N}{(\log N)^{1/2+\epsilon}}
       \ll_\epsilon K_N(v_*) \ll \frac{\sqrt N}{\sqrt{\log N}}
  \]
  on all sufficiently large blocks.
* For \(0\le v<v_*\), \(K_N(v)\ll\sqrt{N\log N}\);
  there is a deterministic \(c_v>0\) with
  \(K_N(v)\ge c_v\sqrt{N\log N}\) on infinitely many blocks.
  For each \(\epsilon>0\), on **all** sufficiently large blocks,
  \(K_N(v)\gg_{v,\epsilon}\sqrt{N\log N}/(\log N)^\epsilon\).

In particular an original-site deletion of size \(o(\sqrt{X\log X})\)
up to \(X\) can globally enforce the upper cap for \(v\ge v_*\),
but cannot enforce any fixed \(v<v_*\) eventually.
For the existence claim delete larger endpoints of all excess pairs
at each target; the construction at the boundary need not have the
bounded collateral from the previous [strictly rarer trimming result](https://github.com/eliottcassidy2000/math/commit/2e5812d8eb75885a2bb762b8458a78aaa632775f).
This is an obstruction to a class of perturbations of this seed, not
to arbitrary deterministic constructions or arbitrary large changes.

## An exact-level cohort

For a fixed \(1<w<e\), let
\[
 q=N^{-I(w)}(\log N)^{-1/2},\qquad S=\sqrt{N\log N},\qquad
 H=\{N\le n<2N:R_A(n)=\lfloor w\log n\rfloor+1\}.
\]
The mass of each marked value is \(\asymp_w q\):
apply Stirling to a Poisson variable of mean \(\lambda_n=\log n+O(1)\)
at \(\lfloor w\log n\rfloor+1\). The
[relative coefficient theorem](https://github.com/eliottcassidy2000/math/commit/77037bb5eace4367b27bb16955209dbf4a5e6109)
compares single and any fixed number of joint exact counts to these
Poisson coefficients with multiplicative error \(1+O_r(N^{-1/2}\log^{5/2} N)\).
Thus
\[
 \mathbb E|H|\asymp_w Nq,\qquad
 \operatorname{Var}(|H|)\ll_w Nq+N^{-1/2}\log^{5/2} N\,(Nq)^2.
\]
As \(I(w)<1\), Chebyshev on powers of two gives \(|H|\asymp_w Nq\)
almost surely on all sufficiently large blocks.

We need the following one-sided forced-site extension. For fixed \(j\),
distinct \(n_i\) in the block and any fixed-size set \(F\) of distinct sites,
\[
 \Pr(F\subset A,\ n_1,\ldots,n_j\in H)
       \ll_{w,j,|F|} q^j\prod_{a\in F}p_a. \tag{1}
\]
Condition on the forced occupied sites and drop every matching edge
incident to \(F\), at most \(|F|\) per color. The event on the left now
forces each remaining count to lie in a fixed-length integer interval
ending at \(\lfloor w\log n_i\rfloor+1\). The matching-coefficient
theorem applies to these restricted edge sets: its deletion recurrence
already runs on all subsets of edges, and all error bounds only
decrease when edges are removed. The reduced means are still
\(\log n_i+O(1)\). Sum the fixed number of Poisson coefficient bounds
for the possible values. A forced site with probability zero just
makes (1) vacuous. It is important not to assume that forcing an
occupied representation leaves the probability of an exact level
unchanged.

## The incidence budget

For \(b<2N\), define \(d_b\) as the number of \(n\in H\) for which
\(n-b\in A\), \(n-b>0\), \(n-b\ne b\). Only sites \(b\in A\) are
used when charging deletions. For distinct \(n_1,\ldots,n_j\) counted
by \(d_b\), the joint event also requires the distinct sites
\(b,n_1-b,\ldots,n_j-b\) to be present. Equation (1), together with
\(\sum_{a\le2N}p_a\ll S\), gives
\[
 \mathbb E[1_{b\in A}(d_b)_j]\ll_{w,j}p_b(Sq)^j .
\]
Writing ordinary powers in falling factorials and summing over \(b\),
\[
 \mathbb E M_r \ll_{w,r} S\sum_{j=1}^r(Sq)^j,\qquad
 M_r=\sum_{b\in A,\ b<2N}d_b^r. \tag{2}
\]
No maximum-degree estimate is needed on the dense side of the wall.

For \(w\ge v\) let \(J=\min_{n\in H}
(\lfloor w\log n\rfloor+1-\lfloor v\log n\rfloor)\).
It is at least one for \(w=v\), and \(\gg_{w,v}\log N\) for \(w>v\).
Any successful deletion incurs the deterministic charge
\[
 |H|J\le\sum_{b\in D}d_b
       \le |D|^{1-1/r} M_r^{1/r}. \tag{3}
\]
A pair with both endpoints deleted may be charged twice, which only
helps this upper estimator of the number destroyed. This inequality
holds simultaneously for all deletions, rather than only policies
independent of the peak locations.

## Lower bounds in the three regimes

**Above the wall.** Choose \(w=v\), so \(Sq=N^{1/2-I(v)}\to0\) by a power.
The factorial bound and a union over all \(b<2N\) show that eventually
\(d_b\) is bounded uniformly on occupied sites. Indeed the failure
probability on a block is \(O_j(S(Sq)^j)\); take fixed \(j\) large.
By (3), \(K_N(v)\gg Nq\).

**On the wall.** Choose \(w=v_*\). Now \(Sq=1\), and (2) bounds
every fixed \(r\)-moment sum by \(O_r(S)\) in expectation.
Markov and Borel--Cantelli give \(M_r\ll_r S(\log N)^2\) eventually
on dyadic blocks, for each fixed \(r>1\). Insert
\(|H|\gg Nq=S/\log N\) and \(J=1\) into (3):
\[
 K_N(v_*)\gg_r S(\log N)^{-(r+2)/(r-1)}.
\]
Any exponent \(1+\epsilon\) in the denominator is allowed by taking
\(r\) large. The loss here is logarithmic, not \(N^\epsilon\).

**Below the wall.** Pick \(w\in(\max(v,1),v_*)\). Then \(Sq\to\infty\);
(2) gives \(\mathbb E M_r\ll S(Sq)^r\). With the same dyadic
Markov threshold and \(|H|J\gg Nq\log N=S^2q\), (3) gives
\(K_N(v)\gg_r S(\log N)^{-2/(r-1)}\) eventually.
To remove the logarithmic loss infinitely often, take \(r=2\).
For each block \(M_2\ll S(Sq)^2\) with probability at least \(3/4\),
and the cohort size has its lower bound with probability \(1-o(1)\).
Thus there is \(c_v>0\) so that \(K_N(v)\ge 2c_v S\) with probability
bounded away from zero. With positive probability this happens
infinitely often. The event \(\limsup_N K_N(v)/S\ge 2c_v\) is a tail
event: under any finite change of the original set by \(f\) sites,
\(K_N(v)\) changes by at most \(f\), since one may additionally delete
all newly present sites, and the reverse comparison also applies.
Kolmogorov's zero-one law gives probability one, yielding the claimed
infinitely many blocks at level \(c_v\).

## Upper bounds and global consequence

Below the wall the Chernoff size bound for the seed allows deleting
all \(O(S)\) sites. For \(v\ge v_*\), \(v<e\), write
\(E_N(v)=\sum_{N\le n<2N}(R_A(n)-\lfloor v\log n\rfloor)_+\).
For \(R_A(n)\le C\log N\) and fixed large \(C\), the same relative
coefficient estimate gives a first moment \(\asymp_v Nq\) and
a variance \(O_v(Nq+N^{-1/2}\log^{5/2} N\,(Nq)^2)\) for this
sum with terms above \(C\log N\) omitted. In detail, the one-target
Poisson masses above the cap decrease geometrically with ratio
bounded away from one, so both the first and second moments of
the excess are \(O_v(q)\); the first step is \(\gg_v q\).
Apply the two-target relative formula to the nonnegative weighted
products to get the covariance bound. Individual Chernoff plus a
union bound (choose \(I(C/2)>2\)) excludes any omitted terms
eventually on dyadic blocks. Consequently \(E_N(v)\ll_v Nq\) there.

For an individual block, picking one endpoint for each excess matching
edge caps the counts with at most \(E_N(v)\) deletions. Globally choose
the larger endpoint, so any deletion below \(X\) was prescribed by
a target no larger than \(2X\). Sum the dyadic bound geometrically:
the total below \(X\) is \(O_v(X^{1-I(v)}/\sqrt{\log X})\),
also when \(v=v_*\). At \(v\ge e\) use any smaller \(v\in(v_*,e)\)
to obtain a sparse enforcing set. For \(v<v_*\) a sparse global
deletion would violate the infinitely-often block bound.
Allowing a mixed modification with a negligible number of deletions
cannot evade this **upper-cap** obstruction, since additions never
destroy old representations. A non-negligible alteration, or a
seed not drawn from this law, is outside the theorem.

## Finite replay of the charge

Exhaust across all subsets of \([1,10]\), cap two, block \(11\)–\(20\).
Check (3) for every feasible deletion at \(r=2\); the marked level is
three. This tests only the deterministic inequality.

~~~javascript
let count=0, criticalExamples=0;
for(let mask=0;mask<1024;mask++){
  const A=Array.from({length:10},(_,i)=>i+1).filter(i=>mask>>(i-1)&1);
  const I=Array.from({length:10},(_,i)=>11+i);
  const reps=(D,t)=>A.flatMap(a=>A.filter(b=>b>a&&a+b===t&&
    !(D>>(a-1)&1)&&!(D>>(b-1)&1)).map(b=>[a,b]));
  const H=I.filter(t=>reps(0,t).length===3);
  const d=Array(11).fill(0);
  for(const t of H)for(const [a,b] of reps(0,t)){d[a]++;d[b]++;}
  const E=d.reduce((s,x)=>s+x*x,0);
  let K=A.length;
  for(let D=mask;;D=(D-1)&mask){
    if(I.every(t=>reps(D,t).length<=2)){
      const del=A.filter(x=>D>>(x-1)&1);
      K=Math.min(K,del.length);
      const debit=del.reduce((s,x)=>s+d[x],0);
      if(debit<H.length||del.length*E<debit*debit)throw Error("energy bound");
      count++;
    }
    if(!D)break;
  }
  if(H.length&&K*E<H.length*H.length)throw Error("minimum bound");
  if(H.length)criticalExamples++;
}
console.log({count,criticalExamples});
~~~

The output is 58,000 feasible seed/deletion pairs checked, and 140 seeds
with a nonempty marked cohort.
