# One uniform layer suffices for Desarguesian coalition packings

The [Fano calculation](https://github.com/eliottcassidy2000/math/blob/e531964761f611e571a9f6b52a1c5d5e4ade844a/research/fano-coalition-exact-shortfall-all-budgets.md) is the q=2 case. [Weil's concurrent all-plane bound](https://github.com/eliottcassidy2000/math/blob/968b4b2665ce0bbd7c0f9212332ded3d28897530/research/weil-projective-plane-sparse-verifier-exact-loss.md) attains the bound using a single line once the baseline is at least q−j. In PG(2,q), spreading that line slack over a dual conic makes the bound sharp after **one** uniform layer, simultaneously for all residues. [Kaczynski independently obtained the plane one-layer result](https://github.com/eliottcassidy2000/abstract-structures/blob/d9a372201fd8347f4ca21e404e124e1d0900add6/abstract-concepts/projective-plane-coalition-exact-eventual-residue-table.md); the hyperplane section below extends the conclusion to higher dimension.

Let N=q²+q+1 and let M(a) maximize the sum of nonnegative integer point marks subject to every line having total at most a. Write a=(q+1)t+j with 0≤j≤q. In PG(2,q), for every t≥1,
```
    M((q+1)t)   = Nt,
    M((q+1)t+j) = Nt+(q+1)j−q       (1≤j≤q).
```
For the [coalition verifier](https://github.com/eliottcassidy2000/abstract-structures/blob/e50e6baa42ab2fe11dd8d201c51b10c030b16cbc/abstract-concepts/singleton-sparse-join-hypergraph-exact-deficit.md), substitute a=floor(d/2). The sharp shortfall becomes q²t in residue zero, and q²t+q(j−1) otherwise. The fractional slope of M is N/(q+1); its eventual difference from the fractional line has least period q+1 since it vanishes exactly at residue zero.

## The pencil bound and its new witness

This upper bound uses only the axioms of a plane. If the total is B, each point p lies on q+1 lines, every other point once in its pencil. Thus B+q x_p≤(q+1)a. Summing all line totals first gives B≤Nt+qj for j≤q. Write B=Nt+qj−k. If j>0 and k<q−j, then every x_p≤t+(j+k)/q<t+1, whence B≤Nt, contrary to B≥Nt+qj−(q−j−1)>Nt. Thus k≥q−j, as desired. At j=0 take x_p=t.

For j>0 choose h=q+1−j lines with no three concurrent. In PG(2,q), take any h points of the conic (1,u,u²) for u in F_q, together with (0,0,1), in the **dual** plane. Three finite points give a nonzero Vandermonde determinant; with the point at infinity the determinant reduces to a nonzero difference of two parameters. This works also in characteristic two. Put
```
    x_p=t+1− number of selected lines through p.
```
No point loses more than two, so t≥1 suffices. An unchosen line meets each chosen line once and therefore has mark sum a. A chosen line contributes q+1 to its own correction, rather than one, so has sum a−q. Thus exactly h lines carry slack q and the others are tight. The total is Nt+(q+1)j−q. This proves the same improvement in any projective plane whose dual contains an h-arc; it does not presume that arbitrary planes admit a dual conic.

The zero-layer exception cannot be removed. For j=2, a point of weight two excludes every other positive point, so maxima beyond two are exactly ordinary arcs. A 2-arc has at most q+2 points by counting secants through one of its points. For odd q, if equality held, all lines would meet that arc in zero or two points; the pencil through an external point would partition q+2 odd points into pairs. Thus the maximum is q+1, attained by the conic. For even q, add (0,1,0) to the same conic: no line through it contains two finite conic points, since u→u² is injective, and the line through both infinite points has no finite conic point. The maximum is then q+2. In particular at q=3 the raw cap two allows four marks, while the positive-layer formula needs no correction.

## Higher-dimensional hyperplane masks

There is a direct higher-dimensional extension. In PG(s,q), s≥2, let N be the number of points, R=(q^s−1)/(q−1) the size of each hyperplane and the size of a point pencil, and L=(q^(s−1)−1)/(q−1) the pair incidence count. Then N=qR+1, R=qL+1, R−L=q^(s−1) and R²−LN=R−L. For every h=1,…,q the exact value at the following capacity is
```
 a = R(t+1)−hL  = Rt+(q−h)L+1,
 M(a) = N(t+1)−hR = Nt+(q−h)R+1,    t ≥ min(s,h)−1.
```
These are q exact nonzero residue classes per R, not a claim for every intermediate residue when s>2. The class h=q has the stronger onset t=0: the uniform layer plus one unit at a single point works for all t≥0, because this capacity is Rt+1.

To prove the upper bound, write B_0=N(t+1)−hR. The pencil through p gives L B+(R−L)x_p≤R a, and R a−L B_0=(R−L)(t+1). If B>B_0 each x_p is at most t by integrality, impossible since B_0>Nt. To attain B_0, choose h hyperplanes with dual normal vectors (1,u,u²,…,u^s) for distinct u in F_q. No point lies on more than s of these hyperplanes: its coordinate vector gives a nonzero polynomial of degree at most s, whose roots are exactly the selected hyperplanes through that point. Mark each point t+1 minus the number of chosen hyperplanes through it. This is nonnegative at the stated t. Any unchosen hyperplane meets each chosen hyperplane in L points, so it has mark sum a; each chosen hyperplane has mark sum a−(R−L). The total is B_0 by counting chosen incidences. At h=q the pencil certificate separately proves the exact singleton increment. In dimension two L=1, so these residues are the entire positive part of the plane table. The orders PG(3,2), PG(3,3), PG(3,5), PG(3,7), PG(4,2), PG(4,3), PG(5,2) were checked at each h and the first three t above its stated threshold (72 line-incidence witness checks in total).

## Replay

Using point and line representatives (1,x,y), (0,1,y), (0,0,1) with incidence given by zero dot product, checked all 308 conic witnesses at fields of prime order 2,3,5,7,11,13,17,19 with t=1,…,4 and j=1,…,q. Independently enumerate marks, pruning at the first violated line: at q=2, caps 0…12 give 0,1,4,7,8,11,14,15,18,21,22,25,28; at q=3, caps 0…3 give 0,1,4,9. These are constraints on installed coalition masks in an abstract verifier, not a construction of fixed Rule 30 offsets.