---
status: PROVED
scope: Sparse dependent alteration of a critical random additive basis; Erdős 66 remains open
date: 2026-12-11
---

# Raising the logarithmic floor by repairing all rare deficits

Write \(R_A(t)\) for the number of unordered representations by **distinct**
positive elements of \(A\). Let \(A\) be independent with
\(p_j=\min(1,\sqrt{2\log j/(\pi j)})\) for \(j\ge 2\); the first site's
probability is arbitrary. Put \(I(x)=1-x+x\log x\), for \(0<x<1\), and
let \(x_{1/2}\) be the smaller root of \(I(x)=1/2\) (about \(0.187\)).

**Theorem.** For each fixed \(0<x<x_{1/2}\), almost surely one can obtain
\(A^+=A\cup B\), \(A\cap B=\varnothing\), with
\[
 R_{A^+}(t)=\max\{R_A(t),\lfloor x\log t\rfloor\}+o(\log t)
\]
uniformly as \(t\to\infty\). In fact the error is nonnegative for all
sufficiently large \(t\), and bounded by \(O((\log t)^{1-\delta})\) for
some \(\delta>0\). For every \(\epsilon>0\) the added set has
\(B(X)=O(X^{1-I(x)+\epsilon})\) almost surely. Thus the independent
model's normalized dyadic minimum rises from zero to \(x\) and its
dyadic maximum is unchanged. For the ordered convolution in
[the actual question](https://conjectures.io/problems/erdos66-erdos-66),
these constants double; diagonals change counts by at most one.
This lifts the lower extreme but does not establish a limiting ratio.

## Joint rarity with forced occupied sites

Let \(\beta=I(x)>1/2\) and let \(H=\{h\ge2:R_A(h)\le \lfloor x\log h\rfloor\}\).
For distinct \(h_1,\ldots,h_r\) (not necessarily comparable) and any set \(F\)
of distinct sites, with \(r,|F|\) bounded by fixed constants,
\[
 \Pr(h_1,\ldots,h_r\in H,\ F\subset A)
       \ll_{r,|F|,x}\left(\prod_{h} h^{-\beta}\right)\prod_{j\in F}p_j. \tag{1}
\]
By the [critical mean computation](https://github.com/eliottcassidy2000/math/commit/77037bb5eace4367b27bb16955209dbf4a5e6109)
the mean matching size is \(\lambda_h=\log h+O(1)\). Condition on \(F\)
(if it has zero probability there is nothing to prove), and discard
all edges incident to \(F\). At most \(|F|\) edges per target are removed.
Independently retain each remaining edge with probability \(1-x\).
Conditional on the occupied points, the probability no retained edge is
occupied at both ends equals \(x^{\sum_h R'_A(h)}\), where \(R'_A\) counts
the remaining original edges. The ordinary upper Janson inequality,
applied to joint occupancy of the two endpoints and the private selector,
bounds its expectation by \(\exp(-(1-x)\sum_h\lambda_h+O_{r,|F|,x}(1))\).
Indeed matchings only meet across targets, and their pairwise overlap
contribution is bounded uniformly by
\[
 \sum_v p_v p_{h-v}p_{k-v}
 \le \left(\sum_{v<h}p_v p_{h-v}^2 \sum_{v<k}p_v p_{k-v}^2\right)^{1/2}
 =O(1),
\]
taking nonpositive-index probabilities as zero. Each sum in parentheses
is \(O(\log^{5/2}(2h)/\sqrt h)\) (with its corresponding target), by splitting
at the midpoint and using \(\sum_{j\le H}p_j^2=O(\log^2(2H))\).
On the simultaneous lower-tail event, \(x^{\sum_h R'_A(h)}
\ge x^{x\sum_h\log h}\). Dividing by this lower bound gives (1). No
approximation of the low-target process by independent indicators is used.

## A uniform local count and two small-anchor estimates

For fixed \(\eta>0\), almost surely all intervals of length \(L\ge2\)
contain \(O_\eta(L^{1-\beta+\eta})\) points of \(H\), uniformly in their
position. Take dyadic \(L\), divide the positive line into consecutive
\(L\)-blocks indexed by \(j\ge0\), and apply (1) to their \(r\)-th falling
factorial moments. The sum of \(h^{-\beta}\) in block \(j\) is
\(O(L^{1-\beta}(1+j)^{-\beta})\). Therefore the probability any block
exceeds \(L^{1-\beta+\eta}\) is \(O_r(L^{-r\eta})\), taking \(r\beta>1\).
Sum on dyadic scales and cover intervals by at most two blocks after rounding.
Separately, for any fixed \(K\), almost surely each interval
\([h-(\log h)^K,h+(\log h)^K]\) contains at most a fixed number of
points of \(H\), eventually for **every** integer \(h\): apply (1) with
\(r\beta>1\) and sum \(O_r(h^{-r\beta}(\log h)^{Kr})\).
The two versions serve different purposes: the former works for arbitrarily
early centers relative to the window length, the latter gives a constant
near the target being repaired.

Almost surely \(|A\cap[1,L]|\gg \sqrt{L\log L}\) for all large \(L\), by
Chernoff. Also, uniformly in \(L\ge2\), in \(s\ne0\) and in \(u\),
\[
\begin{split}
 \#\{a\le L:a,a+s\in A\}&=O(\log^2(2L)),\\
 \#\{(a,a')\in(A\cap[1,L])^2:a+a'=u\}&=O(\log^2(2L)).
\end{split}\tag{2}
\]
For sums the distinct edges form a matching, with mean \(O(\log(2L))\)
by the beta-integral estimate (or splitting at \(u/2\)); add one diagonal
and double. For differences, reduce negative shifts to positive by swapping
the endpoints, which does not increase the smaller one beyond \(L\).
For \(1\le s\le L^2\) the edges form paths, hence split into two matchings
each with mean \(O(\log^2(2L))\), by Cauchy–Schwarz and eventual
monotonicity of \(p_j\). Chernoff and a union bound give summable failures
on dyadic \(L\) for both assertions. For \(s>L^2\) the edges are already
disjoint, with mean \(O(\sqrt{L\log L}\sqrt{\log s/s})\); the sum over
these \(s\) of the eighth factorial-moment bounds is
\(O(L^{-2}\log^8(2L))\). These also sum on dyadic \(L\); monotonicity
extends the assertions to general \(L\).

## Plant only the missing logarithmic budget

Choose \(\kappa>2\) and \(\eta>0\) so close to \(2,0\), respectively, that
\(\kappa(1-\beta+\eta)<1\). In increasing order of \(h\in H\), plant
\(\lfloor x\log h\rfloor-R_A(h)\) new points \(b=h-a\) with
\(a\in A\), \(a\le L_h=\lfloor(\log h)^\kappa\rfloor\).
Choose any available anchors subject to \(b>a\) and \(b\notin A\cup B\);
if a small target cannot be filled, plant as many as available.
The anchor pool has size \(\gg (\log h)^{\kappa/2}\sqrt{\log\log h}\).
At most \(2R_A(h)+1=O(\log h)\) are barred by \(b\in A\) or the diagonal
for large \(h\); \(b<a\) then cannot occur. Only a constant number of
previous labels in \([h-L_h,h]\) could have used a candidate \(b\),
and each planted \(O(\log h)\) points. Thus every large deficit is
filled through distinct new points. Give each \(b\) its unique source
label \(h\). For \(b\le X\), \(h\le2X\) eventually. The local count
above gives \(B(X)\ll X^{1-\beta+\eta}\log X\), and the same counting
argument for arbitrarily small \(\eta\) yields the stated size bound.

## Bounding all collateral representations at once

At a target \(t\), any new representation involves source labels at most
\(2t\) for all large \(t\), since \(b=h-O((\log h)^\kappa)\) and \(b<t\).
Write \(L=\lceil(\log(2t))^\kappa\rceil\). The contributions with one
summand in \(B\) and source \(h=t\) are exactly the planted budget.
All others are controlled below.

**One new point.** If \(r\) different source labels contribute, choose one
actual pair for each. Their new points are distinct by labels, so the
forced old sites \(t-h+a\) are distinct. Drop the demand that \(a\in A\),
sum over \(1\le a\le L\), and use (1) for the labels and forced old sites.
Writing \(W(s)=\sum_{2\le h<s}h^{-\beta}p_{s-h}\), the probability is at
most \(C_r(\sum_{1\le a\le L}W(t+a))^r\).
Splitting at the midpoint gives \(W(s)\ll s^{1/2-\beta}\sqrt{\log(2s)}\)
since \(1/2<\beta<1\). Choose \(r(\beta-1/2)>1\) to sum over \(t\).
Consequently there are only \(O(1)\) contributing labels eventually.
Every nonplanted label contributes \(O(\log^2(2L))\) by the difference
bound in (2) with shift \(t-h\).

**Two new points.** Form the simple graph of distinct candidate source pairs
\(h,k\in H\) with \(t+2\le h+k\le t+2L\). Its degree is
\(O(L^{1-\beta+\eta})\) by the uniform interval count.
Let \(V=\sum_{h,k\ge2:\ t+2\le h+k\le t+2L}h^{-\beta}k^{-\beta}\).
The elementary power convolution bound is \(V\ll L t^{1-2\beta}\).
An \(r\)-edge matching uses \(2r\) distinct labels, so (1) gives
probability at most \(C_r V^r\); choose \(r(2\beta-1)>1\).
Eventually a maximal matching has bounded size and its endpoint set
covers all edges. Thus the graph has \(O(L^{1-\beta+\eta})\) edges.
Equal labels, not included in this graph, are at most the number of
\(H\) points in \([(t+2)/2,(t+2L)/2]\), the same bound.
For any given source pair, equal or distinct, the two small
anchors must sum to \(h+k-t\), so (2) bounds its contribution by
\(O(\log^2(2L))\). This includes an upper bound for any ordering
ambiguity and does not assume that equal-source pairs are impossible.

The total collateral is therefore
\(O(L^{1-\beta+\eta}\log^2(2L))=O((\log t)^{1-\delta})\) for suitable
\(\delta>0\). All exceptional target sets above are finite by
Borel–Cantelli; the argument is simultaneous over the infinite tail.
The block-extreme conclusion now follows from the linked original
independent-model theorem and the uniform alteration formula.

## Finite check of the bookkeeping (not an asymptotic test)

This JavaScript checks all 4,096 initial subsets of \([1,12]\), with a
two-representation toy floor, verifying the disjoint representation
decomposition at 94,208 target/seed pairs. Early failures to find enough
anchors are allowed, exactly as in the proof.

~~~javascript
let rows=0, planted=0, misc=0;
for(let mask=0;mask<4096;mask++){
  const A=new Set(Array.from({length:12},(_,i)=>i+1).filter(i=>mask>>(i-1)&1));
  const B=new Map();
  const r=(S,t)=>[...S].filter(a=>a<t-a&&S.has(t-a)).length;
  for(let h=5;h<=12;h++){
    const need=Math.max(0,2-r(A,h));
    let k=0;
    for(const a of A){
      if(k>=need)break;
      const b=h-a;
      if(a<=3&&b>0&&!A.has(b)&&!B.has(b)){B.set(b,h);k++;}
    }
  }
  const U=new Set([...A,...B.keys()]);
  for(let t=2;t<=24;t++){
    const X=[...B].filter(([b,h])=>A.has(t-b));
    const Y=[...B].filter(([b,h])=>b<t-b&&B.has(t-b));
    const P=X.filter(([b,h])=>h===t).length;
    const M=X.length-P+Y.length;
    if(r(U,t)-r(A,t)!==P+M)throw Error("decomposition");
    if(P>Math.max(0,2-r(A,t)))throw Error("budget");
    for(const [b,h] of X)for(const [c,j] of Y)if(b===c||b===t-c)throw Error("shared new site");
    rows++;planted+=P;misc+=M;
  }
}
console.log({rows,planted,misc}); // 94208, 14220, 92526
~~~

**Remaining bottleneck.** The proof needs \(I(x)>1/2\) twice, for
bounded cross-source complexity and for the two-source matching bound.
It says nothing against target-sensitive alterations at higher levels;
the absolute bounds here do not separate the deterministic Erdős problem
from such potential constructions.
