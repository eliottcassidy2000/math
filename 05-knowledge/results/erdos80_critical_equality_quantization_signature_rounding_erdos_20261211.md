---
status: PROVED
scope: Quantization and stability of equality in the critical near-Mantel book bound; unrestricted Erdős 80(ii) remains open
date: 2026-12-11
---

# Only the design points attain the interior critical book bound

Let \(\gamma(n,f)\) be the minimum largest book in a graph with
at least \(n^2/4-nf\) edges, each lying in a triangle. Fix
\(f\sim\kappa n^{2/3}\), \(\kappa>32^{-1/3}\), and let
\(\beta_0>0\) solve \(\beta_0(\beta_0+2\kappa)^2=1\), the interior
[weighted lower bound](https://github.com/eliottcassidy2000/math/commit/92bb6c7c8d4c8e685c696513a2edad7110d76904).
Then
\[
 \liminf_{n\to\infty}\frac{\gamma(n,f)}{n^{2/3}}=\beta_0
 \quad\Longleftrightarrow\quad
 \kappa=\kappa_k:=\frac{k+1}{2(4k^2(k-1))^{1/3}}
 \quad\text{for an integer }k\ge2. \tag{1}
\]
In particular the inequality is **strict between consecutive design
points**, not just past the largest design point. There is no
explicit size of the strict gap here. Sufficiency (even as an actual
limit) is by the
[Steiner provider construction](https://github.com/eliottcassidy2000/math/commit/5135c6c1519ee17d6677ea786db3453db5978746).

Necessity has a structure statement. On any saturating sequence,
put \(L=n^{2/3}\) and \(\lambda=\kappa-\beta_0/2>0\).
After discarding \(o(n)\) core vertices, the missing cross graph is
within \(o(nL)\) edges of paired diagonal complete bipartite blocks
with each side of each block of size \((\lambda+o(1))L\), uniformly.
All but \(o(L)\) essential providers can be rounded to unions of
exactly \(k=1+\beta_0/\lambda\) of those paired blocks, with a total
of \(o(n^2/L)\) changes to vertex-provider incidences. Their block
labels form an approximate pairwise design: the sum over unordered
label pairs of the absolute difference of their coverage from one
is \(o(g^2)\), where \(g\) is the number of paired blocks.
No claim of completing such an approximate design exactly is made.
This is not a proof of the unrestricted logarithmic
[Erdős #80(ii)](https://conjectures.io/problems/erdos80-erdos-80-parts-ii).

## Equality data available before rounding

Write \(\beta=\beta_0\) and suppose a sequence has \(B/L\to\beta\).
Use the bipartite high-degree core and provider rectangles of the
two preceding proofs. Here is the exact scope of the equality data
from the weighted proof.

* The core sides \(X,Y\) have sizes \((1/2+o(1))n\); their missing
  edge count \(M\) satisfies \(2M/(nL)\to\lambda\).
  There are \((t_*+o(1))L\) providers, with
  \(t_*=(\beta+2\kappa)/2\) and \(t_*\beta(\beta+\lambda)=1/4\).
* After omitting \(o(n)\) vertices of irregular defect, and discarding
  \(o(L)\) providers, the retained rectangles \(P_z\times Q_z\),
  on the remaining regular vertices, satisfy
  \[
  |P_z|,|Q_z|=(\beta+\lambda+o(1))L,\qquad
  e(P_z,Q_z)=(\beta(\beta+\lambda)+o(1))L^2
  \]
  uniformly. Every regular endpoint has total original defect
  \((\lambda+o(1))L\); every endpoint in a retained rectangle
  misses \((\lambda+o(1))L\) points of the opposite side of
  *that rectangle*.
* The retained rectangles cover \((1/4-o(1))n^2\) distinct
  **present** core pairs, and their total present-pair multiplicity
  exceeds the number covered by only \(o(n^2)\).

For clarity, these facts do not assume \(\lambda>\beta\), which
was needed only for the last contradiction in the previous note.
The density budget and the unique interior quadratic maximum force
the displayed \(t_*,\lambda\); equality in the decreasing strictly
convex reciprocal weight forces normalized endpoint defects to
concentrate at \(\lambda\) on good edges, hence on both sides of the
core since good edges have density \(1-o(1)\) in \(X\times Y\).
Among regular endpoints every rectangle side is at most
\((\beta+\lambda+o(1))L\) from the book cap. This upper capacity
sums to \((1/4+o(1))n^2\) and coverage needs almost all of it,
giving the rectangles and near-uniqueness above. The within-rectangle
defect then follows by subtracting the book cap from the opposite
side size, and the upper bound on total defect.

## Provider signatures separate holes from present edges

On the regular vertices let \(R_v\) be the set of retained
providers containing \(v\). Write \(d_0=n/(2\beta L)\).
Since a provider containing \(v\) covers at most \(B\) of
its incident core edges, almost every vertex has
\(|R_v|\ge(1-o(1))d_0\), by the coverage count.
On either side the total signature size is
\[
  \sum_{v\text{ on that side}}|R_v|
  =(t_*(\beta+\lambda)+o(1))L^2
  =(1+o(1))\,n d_0/2.
\]
It follows that on each side there is a set of all but \(o(n)\)
vertices with \(|R_v|=(1+o(1))d_0\) uniformly, and the discarded
vertices have total signature size \(o(nd_0)\).
Indeed the near-full set with the lower bound already accounts for
all but \(o(nd_0)\) of the total. The sum of excesses above that
lower bound is \(o(nd_0)\), so one can further discard the
larger-than-normal signatures with a threshold tending slowly to
one. Denote the retained sets by \(X_1,Y_1\).

Use the metric \(\rho(x,y)=|R_x\triangle R_y|\) (it can vanish
on distinct vertices). Double-counting the boundary of a provider
rectangle **in the missing graph** gives
\[
 \sum_{xy\text{ missing, regular}}\rho(x,y)=o(n^2). \tag{2}
\]
In fact for every provider and every member vertex, all but \(o(L)\)
of its missing neighbors are in the opposite rectangle side.
There are \(O(L)\) members per side and \(O(L)\) providers, so
their total count of missing pairs present on exactly one side of
a provider is \(o(L^3)=o(n^2)\). Conversely the present-pair
near-uniqueness says
\[
 \sum_{xy\text{ present, regular}}
       (|R_x\cap R_y|-1)_+=o(n^2). \tag{3}
\]
For \(x\in X_1,y\in Y_1\), a distance at most \(d_0/2\) implies
overlap \(\Omega(d_0)\). Thus only \(o(n^2/d_0)=o(nL)\) present
pairs are that close. By (2), one may choose a positive
\(\epsilon=\epsilon_n\to0\) so slowly that only \(o(nL)\) missing
pairs have distance greater than \(\epsilon d_0\).
In particular this single vanishing radius distinguishes the
two pair types up to \(o(nL)\) errors on \(X_1\times Y_1\),
the scale of the missing graph itself.

## Rounding by disjoint metric balls

Every \(v\in X_1\cup Y_1\) lies in some retained provider
(\(d_0\to\infty\)), hence has \((\lambda+o(1))L\) missing
neighbors among the original regular vertices, by the rectangle
defect statement. Removing the regular vertices outside \(X_1,Y_1\)
costs at most \(o(nL)\) missing pairs, since each such regular
vertex has original defect \(O(L)\). Equations (2)–(3) and a
slow-threshold averaging argument now give near-full sets
\(X_2\subset X_1,\ Y_2\subset Y_1\) with these uniform properties:
for a vertex in either set, the opposite \(X_1\) or \(Y_1\)
ball of radius \(\epsilon d_0\) has at least
\((\lambda-o(1))L\) points; the ball of radius
\(10\epsilon d_0\) has at most \((\lambda+o(1))L\).
For the first assertion discard vertices with too many missing
neighbors lost or too many missing neighbors above the small
radius. For the second discard those with too many present
neighbors at distance at most \(10\epsilon d_0\), using (3).
We can also retain a near-full \(X_3\subset X_2\) whose opposite
small ball contains \((\lambda-o(1))L\) points **in \(Y_2\)**:
removing \(Y_1\setminus Y_2\) loses at most \(o(nL)\) close
pairs, using the original defect bound on those vertices
for missing pairs and (3) for present pairs.

Choose a maximal set of left centers \(x_i\in X_3\) with pairwise
distances greater than \(4\epsilon d_0\). The small balls
\(Y_i=\{y\in Y_1:\rho(x_i,y)\le\epsilon d_0\}\) are disjoint
and each has size \((\lambda+o(1))L\).
Pick \(y_i\in Y_i\cap Y_2\). Start \(X_i\) from the small ball
around \(y_i\) in \(X_1\); these starting balls are disjoint
since each is within \(2\epsilon d_0\) of its left center.
Assign all as-yet unassigned \(X_3\) to a center within
\(4\epsilon d_0\), which exists by maximality.
Then each \(X_i\) is contained in the opposite ball
around \(y_i\) of radius \(5\epsilon d_0\) and has size
\((\lambda+o(1))L\). The left groups cover \(n/2-o(n)\),
so their count \(g=(1+o(1))n/(2\lambda L)\) forces the
disjoint right groups also to cover \(n/2-o(n)\).

Every pair within \(X_i\times Y_i\) is close; by (3) the
total present pairs on these diagonal blocks are \(o(nL)\).
Their total area is \((1+o(1))\lambda nL/2=(1+o(1))M\).
Thus all but \(o(nL)\) missing pairs of the original core occur
there, and the symmetric difference with the full diagonal
block pattern is \(o(nL)\). No expansion or connectivity
assumption about the original sparse missing graph is needed;
the partition is recovered in signature space.

## Integer number of whole groups per provider

Discard another \(o(n)\) vertices so that each remaining vertex
lies in a paired block and misses all but \(o(L)\) of its partner
group. This follows by averaging the \(o(nL)\) diagonal error.
All such extra discarded vertices came from \(X_1\cup Y_1\)
and have signature size \(O(d_0)\); together with the previous
discard, their total provider memberships are \(o(nd_0)=o(L^2)\).
Consequently all but \(o(L)\) providers contain only \(o(L)\)
discarded vertices.

Fix one of the remaining providers. If a nondiscarded vertex
of a left group \(X_i\) belongs to \(P_z\), then almost all
of \(Y_i\) belongs to \(Q_z\): the vertex has all but \(o(L)\)
of its missing neighbors inside \(Q_z\), by the first-stage
rectangle defect. Since at most \(o(L)\) members are discarded,
there is a nondiscarded member of \(Y_i\) in \(Q_z\), which
in turn forces almost all of \(X_i\) into \(P_z\).
The symmetric argument starts with any nondiscarded member
on the right. Hence the labels used by nondiscarded members
are the same on each side, their count is bounded, and each
used label occupies a whole \((\lambda+o(1))L\)-group up to
\(o(L)\) omissions. Apart from these groups there are only
\(o(L)\) members. Since each side has size
\((\beta+\lambda+o(1))L\), this proves
\[
                    (\beta+\lambda)/\lambda\in\mathbb Z .
\]
Writing this integer as \(k\ge2\) gives
\(\beta=(k-1)\lambda,\ \kappa=(k+1)\lambda/2\).
The cubic then gives \(4k^2(k-1)\lambda^3=1\), exactly (1).

For the approximate design assertion, replace the rectangles
by their rounded whole-group versions. Removing the discarded
rectangles (only \(o(L)\)) and changing \(o(L)\) members per
remaining rectangle changes the pair-incidence ledger in
\(\ell^1\) by \(o(L^3)=o(n^2)\).
To change the original core edge status to the ideal off-diagonal
pattern **before** rounding, charge each of the \(o(nL)\) erroneous
pairs at most \(O(d_0)\), its multiplicity on the retained
vertices \(X_1,Y_1\); their total cost is also \(o(n^2)\).
Thus the new coverage multiplicity differs from one on ideal
present cross pairs by total \(o(n^2)\), using (3) and the
near-full original coverage. On a pair of distinct whole groups
the multiplicity is constant, and each such pair has
\((\lambda^2+o(1))L^2\) vertex pairs. Dividing by this count
yields \(o(g^2)\) absolute label-pair error. This completes the
claimed stability without asserting uniqueness of a Steiner
system or an edit-distance completion theorem.

## Finite signature replay

The exact replay takes two affine pair designs, replicates each
label three times per side and adds a private spurious signature
coordinate to every vertex. The pivot balls still recover the
original groups and each original block. This is a small check of
the rounding convention, not a simulation of the asymptotic error.

~~~javascript
let groups=0,blocks=0,rep=0;
for(const q of [5,7]){
  const v=q*q, k=q, S=[];
  for(let m=0;m<q;m++)for(let b=0;b<q;b++)S.push(Array.from({length:q},(_,x)=>q*x+(m*x+b)%q));
  for(let x=0;x<q;x++)S.push(Array.from({length:q},(_,y)=>q*x+y));
  const idx=Array.from({length:v},(_,i)=>S.flatMap((s,j)=>s.includes(i)?[j]:[]));
  const X=[],Y=[];
  for(let i=0;i<v;i++)for(let j=0;j<3;j++){
    X.push({i,a:new Set([...idx[i],S.length+6*i+j])});
    Y.push({i,a:new Set([...idx[i],S.length+6*i+j+3])});
  }
  const dist=(x,y)=>x.a.size+y.a.size-2*[...x.a].filter(z=>y.a.has(z)).length;
  const seeds=[];
  for(const x of X)if(seeds.every(s=>dist(s,x)>8))seeds.push(x);
  if(seeds.length!==v)throw Error("seed count");
  for(const s of seeds){
    const right=Y.filter(y=>dist(s,y)<=2), left=X.filter(x=>dist(s,x)<=8);
    if(right.length!==3||left.length!==3||[...right,...left].some(x=>x.i!==s.i))throw Error("round group");
    groups++;
  }
  for(let z=0;z<S.length;z++){
    const labels=seeds.filter(x=>x.a.has(z)).map(x=>x.i);
    if(labels.length!==k||labels.some(i=>!S[z].includes(i)))throw Error("round block");
    blocks++;
  }
  for(const x of X)for(const y of Y){
    const overlap=[...x.a].filter(z=>y.a.has(z)).length;
    if(overlap!==(x.i===y.i?q+1:1))throw Error("metric split");
    rep++;
  }
}
console.log({groups,blocks,rep});
~~~

Output: 74 groups, 86 blocks, and 27,234 cross signatures checked.
