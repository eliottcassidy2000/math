---
status: PROVED
scope: Sharp near-Mantel subregime of Erdős 80(ii); the unrestricted fixed-density logarithmic question remains open
date: 2026-12-11
---

# The sharp near-Mantel book constant up to the two-thirds scale

Let \(\gamma(n,f)\) be the minimum largest book \(B\) over \(n\)-vertex
graphs with at least \(n^2/4-nf\) edges, every edge in some triangle.
The density parameter \(f\) is allowed to vary. Write
\[
 {\cal K}(B,f)=\max_{0\le t\le2f}t(B+2f-t)=
 \begin{cases}
  2fB,&B\ge2f,\\
  (B+2f)^2/4,&B\le2f.
 \end{cases}
\]

**Theorem.** For \(f\to\infty,\ f=o(n)\), every such graph satisfies
\[
             B\,{\cal K}(B,f)\ \ge\ (1-o(1))\,n^2/4. \tag{1}
\]
In particular, with \(\kappa_0=32^{-1/3}=0.314980\ldots\),
\[
 \boxed{\displaystyle
   \gamma(n,f)=(1+o(1))\,\frac{n}{\sqrt{8f}}
   \quad\text{if }~1\ll f\le(\kappa_0+o(1))n^{2/3}.} \tag{2}
\]
For \(f\sim\kappa n^{2/3}\) with \(\kappa>\kappa_0\),
\(\liminf\gamma(n,f)/n^{2/3}\) is at least the positive root
\(\beta(\beta+2\kappa)^2=1\). For \(n^{2/3}\ll f\ll n\),
\[
                \gamma(n,f)\ge(1/4-o(1))\,n^2/f^2. \tag{3}
\]

[Bollobás–Nikiforov, Theorem 9](https://arxiv.org/abs/math/0405080)
got the leading constant in (2) for \(f\le n^{2/5-\epsilon}\).
[Potechin, Theorem 1.3 and Corollary 1.5](https://arxiv.org/abs/1412.1838)
got the correct order through \(n^{2/3}\) and the lower order in (3),
without these leading constants. The distinction here is a weighted
covering charge for the bipartite core, rather than a maximum-degree
bound at every low-degree vertex. No fixed positive-density-gap
conclusion of the strength of [Erdős #80(ii)](https://conjectures.io/problems/erdos80-erdos-80-parts-ii)
follows from (1).

## A bipartite core without a book-dependent loss of vertices

It suffices to prove (1) on a subsequence with \(B=o(n)\):
if \(B/n\) is bounded below, \(f\to\infty\) makes \(2fB^2\gg n^2\).
Let \(H=\{v:d(v)>9n/20\}\), \(Z=V\setminus H\), \(s=|Z|\).

For any edge \(xy\), \(d(x)+d(y)\le n+B\). Summing gives
\(\sum d(v)^2\le e(n+B)\), and hence
\[
 \sum_v(d(v)-2e/n)^2\le e(B+4f)=o(n^3).
\]
Also \(2e/n\ge n/2-2f\), so \(s=o(n)\).
Every triangle of vertices of degrees \(d_1,d_2,d_3\) has
\(d_1+d_2+d_3\le n+3B\) by inclusion-exclusion for neighborhoods.
Thus \(H\) is triangle-free, and its internal minimum degree exceeds
\(9n/20-s>2|H|/5\) eventually. It is bipartite. For completeness
a triangle-free nonbipartite graph has a shortest odd cycle of
length \(\ell\ge5\), induced. Each outside vertex has at most two
neighbors on it: with three or more, the cyclic gaps are all at least
two and one is odd, so that gap and two spokes form a shorter odd
cycle. Summing degrees on the cycle gives minimum degree at most
\(2|H|/\ell\le2|H|/5\). This is the needed
Andrásfai–Erdős–Sós special case.

Write the bipartition of \(H\) as \(X,Y\), and let
\(M=|X||Y|-e(X,Y)\) count missing cross edges. A crude upper count,
\(e\le (n-s)^2/4+(9/20)ns\), and \(s=o(n)\) first give \(s=O(f)\).
It follows that \(M=O(nf)\) as well, since all \(Z\)-incident
edges total at most \(9ns/20\).

For \(x\in X\) let \(\delta_x=|Y|-d_Y(x)\), and define \(\delta_y\)
symmetrically. Each side's sum of deficits is \(M\).
Choose a threshold \(D\) with \(f+B=o(D)\) and \(D=o(n)\), and keep vertices
of deficit at most \(D\); call a core edge **good** if both endpoints
are kept. There are \(g=(1/4-o(1))n^2\) good edges because
at most \(2M/D=o(n)\) vertices were discarded.
Every good edge belongs to a triangle with third vertex \(z\in Z\).
Call such a \(z\) a provider, and let \(t\) be their number.
For a good edge \(xy\), the triangle degree inequality gives
\(d(z)\le n+3B-d(x)-d(y)\le s+3B+2D=o(n)\).
All other vertices of \(Z\) still have degree at most \(9n/20\).
Counting edges by these two classes and the core yields
\[
 \begin{aligned}
 n^2/4-nf &\le (n-s)^2/4-(|X|-|Y|)^2/4-M\\
           &\qquad+ (9/20)n(s-t)+o(n)t .
 \end{aligned}
\]
As \(s=O(f)=o(n)\), this gives the budget
\[
      t/2+M/n+(s-t)/20+(|X|-|Y|)^2/(4n)
                      \le f+o(f). \tag{4}
\]

## A weighted credit of at most one per provider

For a provider \(z\), let \(P_z\subset X,\ Q_z\subset Y\) be its
neighbors among the kept vertices. A good edge \(xy\) that \(z\) covers
gets credit
\[
             w(x,y)=\frac1{B(B+\min(\delta_x,\delta_y))}.
\]
The sum of credits of all edges covered by **one** \(z\) is at most
one. Indeed, for \(x\in P_z\) the book on \(xz\) shows
\(d_{Q_z}(x)\le B\), and \(|Q_z|\le B+\delta_x\).
Similarly \(|P_z|\le B+\delta_y\).
There are at most \(B\min(|P_z|,|Q_z|)\) covered edges in that
rectangle, and each credit is at most the reciprocal of this
quantity. Empty rectangles contribute nothing.
This charge allows one provider to reuse a missing edge as often
as it wants; it never charges a missing edge as a covered edge.

Every good edge is covered, so \(t\ge\sum_{\rm good} w(x,y)\).
Replacing the minimum by the average and using Jensen gives
\[
 t\ \ge\ \frac{g}{B\bigl(B+(2g)^{-1}
                        \sum_{\rm good}(\delta_x+\delta_y)\bigr)}
 \ \ge\ \frac{g}{B(B+nM/(2g))}. \tag{5}
\]
In the last bound each deficit on the \(X\)-side appears at most
\(|Y|\) times and conversely; the sum is at most \((n-s)M\).
Thus \(tB(B+(2+o(1))M/n)\ge(1-o(1))n^2/4\).
Using (4) in (5), then maximizing over \(0\le t\le2f+o(f)\),
gives (1); the additive \(o(f)\) inside the quadratic and at
its endpoint change its maximum by a relative \(o(1)\).
Differentiating the quadratic gives the two formulas for \({\cal K}\).

## Consequences and the matching construction

At \(B_0=n/\sqrt{8f}\), the first branch applies when
\(B_0\ge 2f\), i.e. \(f^3\le n^2/32\).
The expression \(B{\cal K}(B,f)\) is increasing; continuity handles
an asymptotically vanishing overshoot of this boundary.
The critical and larger-\(f\) bounds follow from the second branch.
In (3) one may assume \(B=o(f)\) since any fixed positive multiple
of \(f\) is already much larger than \(n^2/f^2\).

For the upper bound use the classical construction recorded by
[Bollobás–Nikiforov](https://arxiv.org/abs/math/0405080):
let \(k=\lfloor\sqrt{2f}\rfloor\), split \(n-k^2\) core vertices
as equally as possible into two sides and make them complete
bipartite. Split each side into \(k\) nearly equal groups; for
each of the \(k^2\) pairs of groups put one independent provider
adjacent to both groups. The core product is at least
\(n^2/4-nk^2/2-O(1)\) and the provider edges absorb rounding,
so there are at least \(n^2/4-nf\) edges. Every core edge is covered
by exactly one provider. The largest book is the largest group
size, at most \((1+o(1))n/\sqrt{8f}\).
All groups are nonempty in the stated range.

## Near-extremizers below the critical constant

If \(f=o(n^{2/3})\) and \(B=(1+o(1))B_0\), there is a core as above
with \(s=(2+o(1))f\), \(M=o(nf)\), and
\(|\,|X|-|Y|\,|=o(\sqrt{nf})\).
Indeed \(f=o(B)\), so (5) forces \(t\ge(2-o(1))f\);
all three further nonnegative terms in (4) must then be \(o(f)\).
For a finer kept core take a new threshold
\(D'=\sqrt{B(1+M/n+f)}=o(B)\); it still discards only \(o(n)\) vertices.
For each provider covering a kept edge both its kept neighbor sides
have size at most \(B+D'\). Each provider therefore covers at most
\((1+o(1))B^2\) kept edges. There are at most \(s=(2+o(1))f\)
providers and at least \((1/4-o(1))n^2\) required edges.
Hence the total repeated coverage is \(o(n^2)\), and all but \(o(f)\)
providers cover \((1-o(1))B^2\) edges, with each kept neighbor side
of size \((1+o(1))B\).
This gives approximate rectangle tiling, without claiming that every
near-extremizer is literally a grid of Cartesian groups.

## Finite check of the weighted rule

All nonempty bipartite 3-by-3 cores and all nonempty candidate
provider rectangles: 19,759 positive-capacity checks, covering
36,864 edge occurrences. This verifies the local credit inequality
only, not the asymptotic theorem.

~~~javascript
let witnesses=0,boxes=0;
for(let mask=1;mask<512;mask++){
  const pairs=[];
  const dx=[3,3,3],dy=[3,3,3];
  for(let x=0;x<3;x++)for(let y=0;y<3;y++)if(mask>>(3*x+y)&1){
    pairs.push([x,y]);dx[x]--;dy[y]--;
  }
  for(let a=1;a<8;a++)for(let b=1;b<8;b++){
    const E=pairs.filter(([x,y])=>(a>>x&1)&&(b>>y&1));
    if(!E.length)continue;
    const B=Math.max(...[0,1,2].flatMap(i=>[
      E.filter(p=>p[0]===i).length,E.filter(p=>p[1]===i).length
    ]));
    let sum=0;for(const [x,y] of E)sum+=1/(B*(B+Math.min(dx[x],dy[y])));
    if(sum>1+1e-12)throw Error("router charge");
    witnesses++;boxes+=E.length;
  }
}
console.log({witnesses,boxes});
~~~
