---
status: PROVED
scope: Critical-density constructions and nonattainment for Erdős 80(ii); fixed-density logarithmic question remains open
date: 2026-12-11
---

# Shared holes and pairwise designs on the critical Erdős–Rothschild scale

Let \(\gamma(n,f)\) denote the minimum largest book size in an
\(n\)-vertex graph with at least \(n^2/4-nf\) edges, each of which is
in a triangle. At \(f\sim\kappa n^{2/3}\) write
\(\beta_0=\beta_0(\kappa)>0\) for the root of
\(\beta_0(\beta_0+2\kappa)^2=1\), and put
\(\kappa_0=32^{-1/3}\). The
[weighted near-Mantel bound](https://github.com/eliottcassidy2000/math/commit/92bb6c7c8d4c8e685c696513a2edad7110d76904)
gives \(\liminf\gamma(n,f)/n^{2/3}\ge\beta_0(\kappa)\) for
\(\kappa\ge\kappa_0\). This note addresses sharpness on that branch.

**Results.** For each fixed integer \(k\ge2\), set
\[
 \lambda_k=(4k^2(k-1))^{-1/3},\qquad
 \kappa_k=\frac{k+1}{2}\lambda_k,\qquad \beta_k=(k-1)\lambda_k .
\]
At \(f\sim\kappa_k n^{2/3}\),
\(\gamma(n,f)=(\beta_k+o(1))n^{2/3}\).
These explicit points decrease to \(\kappa_0\) in the density
parameter. In contrast, for **every** fixed
\(\kappa>\kappa_2=3/(2\sqrt[3]{16})\), the above scalar lower bound
is strictly below the true asymptotic lower limit:
\[
        \liminf\gamma(n,f)/n^{2/3}>\beta_0(\kappa). \tag{1}
\]
The proof gives no explicit size of this positive gap. Also, if
\(n^{2/3}\ll f\ll n\), the \(k=2\) construction gives
\(\gamma(n,f)\le(1/4+o(1))n/\sqrt f\);
this is an upper constant for this construction, not a matching
result in that farther regime.
None of these statements decides
[Erdős #80(ii)](https://conjectures.io/problems/erdos80-erdos-80-parts-ii)
at a fixed density below \(1/4\).

## Reusing a missing block without enlarging a book

Take a pairwise design on \(g\) labels, with all blocks of size \(k\)
and every pair of distinct labels in exactly one block.
There are \(t=g(g-1)/(k(k-1))\) blocks. On each side of a bipartite
core make \(g\) groups of size \(d\), one per label. Include all
cross edges except the \(g\) diagonal pairs of groups, those with
the same label. For each design block introduce one independent
provider vertex adjacent to every vertex in those \(k\) groups on
both sides. There are no other edges. The resulting graph has
\[
 n'=2gd+t,\qquad e=g(g-1)d^2+2kdt,\qquad B=(k-1)d. \tag{2}
\]
Each core edge is covered by exactly one provider, because its two
distinct labels determine the design block. The edge joining
a provider to one of its neighbors has exactly \((k-1)d\) common
neighbors: all groups on the opposite side in that block except
the matching missing group. So the largest book and the
every-edge-in-a-triangle condition are exact, not just asymptotic.

For fixed \(k\), [Wilson's existence theorem](https://www.sciencedirect.com/science/article/pii/0097316575900679)
supplies these designs for all sufficiently large
\(g\equiv1\bmod k(k-1)\). Choose \(g=(a+o(1))n^{1/3}\) in that
progression, let \(d=\lfloor(n-t)/(2g)\rfloor\), and pad with isolates.
Then
\[
 \frac{n^2/4-e}{n^{5/3}}=\frac{a^2}{2k(k-1)}+\frac1{4a}+o(1),
 \qquad
 \frac B{n^{2/3}}=\frac{k-1}{2a}+o(1). \tag{3}
\]
Indeed the deficit divided by \(n\) is \((t+d)/2+O(n^{1/3})\)
for \(a\) in any fixed positive compact range: the \(t\) removed
core slots and the missing group pairs are the leading costs;
padding and provider edges are lower order.

At \(a=1/(2\lambda_k)\) we have \(d\sim\lambda_k n^{2/3}\) and
\(t\sim k\lambda_k n^{2/3}\), so (3) reads \((\kappa_k,\beta_k)\).
The derivative of its deficit profile at that \(a\) is strictly
positive: multiply it by \(4a^2\) to get \(2k-1>0\).
Thus choose \(g\) a vanishing relative amount below this value,
large enough to absorb both the rounding error and
\(f/n^{2/3}-\kappa_k=o(1)\). This gives the required **at least**
\(n^2/4-nf\) edges for every sufficiently large \(n\).
The lower bound matches since
\(\beta_k(\beta_k+2\kappa_k)^2=4(k-1)k^2\lambda_k^3=1\),
with \(\beta_k\le2\kappa_k\).
For \(k=2\) the design is simply all unordered pairs,
and for \(f\gg n^{2/3}\) choose \(g=(2-o(1))\sqrt f\)
slightly below \(2\sqrt f\). Then \(t\sim2f\) and
\(d\sim n/(4\sqrt f)=o(f)\).
The exact ledger (2) permits a relative decrease \(o(1)\) in \(g\)
to pay for the lower-order missing-group, padding, and \(t^2/n\)
terms in the deficit. This yields the stated \(1/4\) upper constant.

## Why equality is impossible once the holes are wider than the book

Suppose to the contrary that for fixed \(\kappa>\kappa_2\) there
are graphs on a subsequence with \(f/n^{2/3}\to\kappa\) and
\(B/n^{2/3}\to\beta=\beta_0(\kappa)\).
Use the core \(X,Y\), missing count \(M\), deficits \(\delta_v\),
good core edges and \(t\) providers from the weighted bound.
Write \(L=n^{2/3}\), \(g_e\sim n^2/4\) for the number of those edges.
The budget and weighted charge there were
\[
 \frac{t}{2}+\frac M n\le f+o(f),\qquad
 t\ge\sum_{xy\text{ good}}\frac{1}{B(B+\min(\delta_x,\delta_y))}.
 \tag{4}
\]
The average of \((\delta_x+\delta_y)/2\) over good edges is at most
\(nM/(2g_e)\). Equality in the continuous optimization of (4)
forces
\[
        t/L\to(\beta+2\kappa)/2 = t_*,\qquad
        2M/(nL)\to\lambda=2\kappa-t_*=\kappa-\beta/2. \tag{5}
\]
To see this, take any convergent subsequence of the bounded two
normalized quantities; at equality the strictly concave quadratic
\(t_*(\beta+2\kappa-t_*)\) must attain its unique interior maximum,
and a positive deficit budget cannot be left unused. Here
\(\kappa>\kappa_2\) implies \(\lambda>\beta\), by evaluating when
\(\kappa=3\beta/2\) in the cubic equation.

We next justify the uniformity needed for a geometric obstruction.
For a uniformly selected good edge put
\(U=(\delta_x+\delta_y)/(2L)\), \(V=\min(\delta_x,\delta_y)/L\), and
\(\psi_b(u)=1/[b(b+u)]\) for \(b=B/L\).
The chain
\[
        t/L\ \ge\ (g_e/n^2)\mathbb E\psi_b(V)
        \ \ge\ (g_e/n^2)\mathbb E\psi_b(U)
        \ \ge\ (g_e/n^2)\psi_b(\mathbb E U)
\]
uses \(L^3=n^2\); by (5) and \(\mathbb E U\le nM/(2g_eL)\)
both ends force asymptotic equality. The function is strictly
decreasing, so \(\mathbb E U\to\lambda\).
Its difference from the tangent at \(\mathbb E U\) is bounded
below away from zero off any fixed neighborhood of \(\lambda\),
uniformly for \(b\to\beta>0\). Thus \(U\to\lambda\) in probability.
The preceding inequality in the chain, and the fact that \(U\)
is bounded with probability \(1-o(1)\), give \(V\to\lambda\)
in probability as well. Therefore both endpoint deficits
divided by \(L\) tend to \(\lambda\) on a random good edge.
The core is balanced to relative \(o(1)\) and good edges omit
only \(o(n^2)\) of all \(X\times Y\) pairs. It follows that all but
\(o(n)\) vertices on each side have deficit \((\lambda+o(1))L\),
with a uniform \(o(1)\) on those retained vertices.
Call these vertices regular.

For each provider, restrict its neighborhoods \(P_z,Q_z\) to regular
vertices. Whenever those sides are both nonempty their sizes are at
most \((\beta+\lambda+o(1))L\) by the same page count on provider edges.
The number \(E_z\) of core edges it covers inside this rectangle is
at most \(B\min(|P_z|,|Q_z|)\). From (5),
\(t_*\beta(\beta+\lambda)=1/4\). Therefore the sum of these upper
capacities is \((1/4+o(1))n^2\), and all but \(o(n^2)\) core pairs
must in fact be covered. Consequently all but \(o(L)\) providers
meet the capacity up to a relative \(o(1)\); discard the rest.
For the remaining providers,
\[
 |P_z|,|Q_z|=(\beta+\lambda+o(1))L.
\]
Every \(x\in P_z\) misses at least \((\lambda-o(1))L\) vertices
of \(Q_z\) because it has at most \(B\) neighbors there, and every
\(y\in Q_z\) similarly misses at least \((\lambda-o(1))L\)
of \(P_z\). All errors are uniform after the discards.

Select one regular \(x\) whose edges to \(\Omega(n)\) regular
vertices \(y\) are covered by these providers; such an \(x\)
exists since only \(o(n^2)\) covered pairs were discarded.
If \(x'\) shares any of those rectangles on the left with \(x\),
their sets of missing regular right-neighbors overlap on at least
\((\lambda-\beta-o(1))L\) vertices: each misses \((\lambda-o(1))L\)
of the same right side of size \((\beta+\lambda+o(1))L\).
Let \(S_x\) consist of the regular left vertices sharing at least
\((\lambda-\beta)L/2\) missing regular right-neighbors with \(x\).
Then \(|S_x|=O(L)\). Indeed \(x\) has \(O(L)\) missing neighbors
in total, and each of its regular missing right-neighbors misses
only \(O(L)\) left vertices. Double count these overlaps.

Every one of the \(\Omega(n)\) chosen covered right vertices \(y\)
belongs to some surviving rectangle with \(x\), whose left side
lies entirely in \(S_x\). Hence it misses \(\Omega(L)\) vertices
of that same pool. This creates \(\Omega(nL)\) missing pairs
incident with \(S_x\), although \(|S_x|=O(L)\) and each of its
regular vertices has deficit \(O(L)\). The upper bound \(O(L^2)\)
contradicts \(L=o(n)\). This proves (1).
The obstruction uses the fact \(\lambda>\beta\) and does not
settle nonintegral ratios between the matching design points.

## Exact finite replay

The replay checks (2) on complete pair designs, the Fano plane,
and three small affine planes, with four group sizes each.
It counts all common neighbors for every edge. The asymptotic
existence and strict-gap arguments do not depend on this finite test.

~~~javascript
const cases=[];
for(let g=2;g<=8;g++){
  const blocks=[];for(let i=0;i<g;i++)for(let j=i+1;j<g;j++)blocks.push([i,j]);
  cases.push({g,k:2,blocks});
}
for(const q of [2,3,5]){
 const blocks=[];
 for(let m=0;m<q;m++)for(let b=0;b<q;b++)
   blocks.push(Array.from({length:q},(_,x)=>q*x+((m*x+b)%q)));
 for(let x=0;x<q;x++)blocks.push(Array.from({length:q},(_,y)=>q*x+y));
 cases.push({g:q*q,k:q,blocks});
}
const fano=[];
for(let i=1;i<=7;i++)for(let j=i+1;j<=7;j++)if((i^j)>j)fano.push([i-1,j-1,(i^j)-1]);
cases.push({g:7,k:3,blocks:fano});
let graphs=0,edgeChecks=0;
for(const {g,k,blocks} of cases)for(let d=1;d<=4;d++){
 const t=blocks.length,n=2*g*d+t,A=Array.from({length:n},()=>new Set());
 const add=(x,y)=>{A[x].add(y);A[y].add(x);};
 for(let i=0;i<g;i++)for(let j=0;j<g;j++)if(i!==j)
   for(let a=0;a<d;a++)for(let b=0;b<d;b++)add(i*d+a,g*d+j*d+b);
 for(let z=0;z<t;z++)for(const i of blocks[z])for(let a=0;a<d;a++){
   add(2*g*d+z,i*d+a);add(2*g*d+z,g*d+i*d+a);
 }
 let E=0,B=0;
 for(let x=0;x<n;x++)for(const y of A[x])if(x<y){
  let w=0;for(const z of A[x])if(A[y].has(z))w++;
  if(w!==(y<2*g*d?1:(k-1)*d))throw Error("marked book");
  E++;B=Math.max(B,w);
 }
 if(E!==g*(g-1)*d*d+2*k*d*t||B!==(k-1)*d)throw Error("count");
 graphs++;edgeChecks+=E;
}
console.log({graphs,edgeChecks});
~~~

Output: 44 graphs and 34,560 edges checked.
