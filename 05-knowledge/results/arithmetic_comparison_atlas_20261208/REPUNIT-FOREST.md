# The one-prime move graph is a forest of repunit-controlled components

Use the [one-prime move classification](README.md). For a fixed reduced denominator \(c>1\), take vertices \(a/c\in(0,1)\) with \(\gcd(a,c)=1\). Join two when their full two-coordinate valuation data \((v_q(x),v_q(1-x))\) agree at every prime except one; color the edge by that exceptional prime. The classification shows that every such edge preserves the reduced denominator, so these are exactly the slices of the full graph.

## Exact edge inventory

A color \(p\) occurs iff \(c=1+P+\cdots+P^{\ell-1}\) with \(P=p^d\), \(d\ge1\) and \(\ell\ge2\). For a fixed \(c,p\), there is at most one pair \((d,\ell)\): \(d=v_p(c-1)\), then the length is unique. The exact number of \(p\)-edges is \(\varphi(\ell)\). Their lower endpoints, for \(1\le j<\ell\), \(\gcd(j,\ell)=1\), are
\[
 x=\frac{P^j-1}{P^\ell-1},\qquad
 y=P^{\ell-j}x
\]
as upper endpoints. Indeed the move classification gives \(d=\gcd(u,v)\), \(\ell=(u+v)/d\), \(j=v/d\). Conversely these parameters have that gcd, hence reduced denominator \(c\), and yield a genuine edge. Distinct \(j\) give distinct lower endpoints. Every vertex has at most one edge of a given color: at the lower endpoint \(v_p(1-x)=v\) fixes \(j\), while at the upper endpoint \(v_p(x)=u\) does the same.

## Forest, and the precise first obstruction to independent gluing

For each color \(p\) in a connected component there is **at most one edge of that color in the entire component**. On any edge of another color the full \(p\)-valuation pair is unchanged. On a \(p\)-edge the two possible labels are \((0,dj)\) and \((d(\ell-j),0)\); the sum of their positive depths is the fixed number \(d\ell\). Thus following the graph preserves \(j\) for that prime (or leaves the vertex in a \(p\)-state which never permits a move). Only one \(p\)-edge on the denominator slice has that \(j\). A closed simple cycle would have to use each changed color at least twice to restore its starting local label. The graph is therefore a forest, and the colors on any path are all distinct. This is a sharper obstruction than the absence of commuting squares.

Let \(r(c)\) be the number of prime-power bases in which \(c\) is a repunit of length at least two. Every component has at most \(r(c)+1\) vertices. The lower endpoint \(1/c\) has degree exactly \(r(c)\): take \(j=1\) in every color. Hence its whole component is the corresponding star. In particular there is a fork somewhere at denominator \(c\) **iff** \(c\) has two differing prime-power repunit bases, a restriction of the [Goormaghtigh equation](https://www.labri.fr/perso/zvonkin/Research/Projective-primes.pdf#page=15). This interpretation does not require solving that equation. There is a literal projective interpretation of the edge criterion: each base (P) is a finite-field size and (c) is the number of points in PG(ℓ−1, P). The φ(ℓ) allowed slots are the units of the length-ℓ clock, not the points of the projective space. Thus 31 permits both PG(4,2) and PG(2,5); the different local charts are not thereby an incidence isomorphism.

## Examples that separate the mechanisms

* \(c=7=1+2+4\) and \(c=21=1+4+16\) each have just two edges, both colored 2. For \(c=21\) these are \(1/21\to16/21\) and \(5/21\to20/21\). No other prime dividing \(c-1\) yields a repunit.
* \(c=63\) in base 2 has length six and still gives just two edges, \(1/63\to32/63\) and \(31/63\to62/63\). The other candidate is base 31, which does not work. Thus these data do not distinguish forbidden Chan–Pak values from 63; they measure exactly a different arithmetic relation.
* \(c=31=1+2+4+8+16=1+5+25\) has a literal fork: \(1/31\to16/31\) (color 2) and \(1/31\to25/31\) (color 5). They cannot be recombined in a square. This is a finite example of two perfectly good individual returns with no joint return.
* \(c=p^d+1\) has precisely one edge, regardless of the primality of \(c\): \(c-1\) has only the candidate prime \(p\), whose length is two. This includes every Fermat denominator.

The operative data are the two views at each place, their shared affine relation, and the color of the changed place. Dropping the color or depth discards the obstruction. Conversely a proposed independent multicolor selector is already ruled out if it claims to factor entirely through these one-place moves at a fixed denominator. It must change another resource (the denominator, more than one local place, or the observable itself).
