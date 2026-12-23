# 212 — Exact monomial Hilbert frontier at the first two overlap debts

Dec 23, 2026. Cycle 4/223. Source [212](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000212-weak-froberg-conjecture) proves weak Fröberg bounds, including a Boolean square-zero version for dm≥n. Read intro, Boolean round trip, the arbitrary-degree defect induction in full and portions of its constructions. No Lean rerun. The new theorem is about the *monomial* subclass, where the Hilbert series is an independence polynomial of a uniform hypergraph. It gives a coefficientwise minimum at n≥dm and across its first two overlap deficits.

## Setup and detachment operation

Let R_n=K[x_1,...,x_n]/(x_i²), over any field. Take m distinct degree-d squarefree monomials, d≥2. Their supports form a d-uniform hypergraph H; the quotient Hilbert series I_H(z) counts vertex sets containing no edge. This statement does not require characteristic two.

Suppose v is used in more than one edge and w is isolated. Move v to w in one of its incident edges (or any nonempty proper group of those edges). The new H' has I_H'(z)≤I_H(z) coefficientwise. Fix a vertex subset S outside {v,w}. If S already contains an unaffected edge it contributes nothing in either graph. Otherwise let A indicate that S completes at least one edge remainder in the retained group, B in the moved group. Originally the presence of v is forbidden if A or B; w is free. Afterwards v is forbidden iff A and w iff B. For (A,B) other than (1,1) the allowable choices of v,w have identical size counts; in case (1,1) their generating polynomials are 1+z before and 1 afterwards. Multiply by z^|S| and sum. This proves the coefficientwise claim, with an exact expression for the saving. Each detachment uses one new vertex and keeps the m edges distinct.

## Exact minima

Write t=z/(1+z), u=t^d, and B=1−u. For a hypergraph on n vertices, I_H(z)=(1+z)^n times the probability that independent t-retention of vertices contains no edge, as a polynomial identity.

1. If n≥dm, detach until all edges disjoint. The coefficientwise minimum is

       (1+z)^(n−dm) ((1+z)^d−z^d)^m.

2. If n=dm−1 (m≥2), detach until all n vertices are used. Exactly one incidence is repeated, so exactly two edges share a single vertex, with all others disjoint. The minimum is

       (1+z)^n (1−2u+t^(2d−1)) B^(m−2).

3. If n=dm−2 (m≥3), detach until all n vertices are used. Then a path of three hyperedges, with two distinct shared vertices at its two seams and every other edge disjoint, is coefficientwise optimal. The minimum is

       (1+z)^n C B^(m−3),
       C=1−3u+2 t^(2d−1)+u²−t^(3d−2).

All expressions are actual Hilbert polynomials (the rational notation cancels), and the constructions attain every degree simultaneously.

### Proof of case 3

With exactly two incidence repetitions there are only four possible patterns among the intersecting edges:

- One pair shares two vertices (requires distinct edges, hence d≥3);
- Three edges share one vertex (one degree-three vertex);
- Two different pairs share two distinct vertices (either disjoint pairs or a chain).

Write v=t^(2d−1), w=t^(3d−2), P=1−2u+v, P₂=1−2u+t^(2d−2), S=1−3u+3v−w. Inclusion-exclusion gives the competing probabilities P₂ B^(m−2), S B^(m−3), P² B^(m−4) (if m≥4), and C B^(m−3). Their differences from the chain are exactly

       (P₂B−C) B^(m−3) = t^(2d−2)(1−t)² B^(m−3),
       (S−C) B^(m−3)   = t^(2d−1)(1−t) B^(m−3),
       (P²−CB) B^(m−4)= t^(3d−2)(1−t)² B^(m−4).

For the last equality use uv=t*w and uw=v². After multiplying by (1+z)^n, each is a power of z times a nonnegative power of (1+z) times ((1+z)^d−z^d)^j. The remaining nonnegative exponents are respectively d−2, d−2, d−2. Therefore every competitor has coefficientwise at least the chain series. For m=2 the only feasible fully covered pattern is a pair with overlap two (d≥3). For the stated range m≥3 the chain exists for every d≥2.

At d=2 these are respectively disjoint edges, a path on three vertices plus disjoint edges, and a path on four vertices plus disjoint edges. At n=2m−2 the extremal chain factor is 1+4z+3z². In particular at m=4,n=6 the min is (1+4z+3z²)(1+2z)=1+6z+11z²+6z³. For d=3,m=3,n=7 the chain gives 1+7z+21z²+32z³+23z⁴+5z⁵, obtained by direct inclusion-exclusion; alternatively use the formula above.

## First overlap discrepancy before saturation

When n≥dm, an overlapping H first exceeds the disjoint-edge minimum at degree L=min_{E≠F}|E∪F|, strictly less than 2d. At every smaller degree no set contains two edges, so incidence subtraction is exact for both families. At degree L the excess is

       ∑_{|S|=L} max(0,#edges contained in S−1),

positive and explicit. Thus the first lost monomial is governed by the largest physical overlap, not merely total incidence count.

The weak Fröberg series from 212 is a general lower bound for Boolean forms in characteristic two under dm≥n. These exact monomial optima are not a claim that generic nonmonomial systems attain the same values. Indeed separation of the monomial and general-form regimes matters: at n=dm the monomial product and the raw predicted series first differ at degree d+1 by dm, when that predicted coefficient is positive, before any later truncation.

## Historical joins

- [Perfect Mondrian axis graphs](https://github.com/eliottcassidy2000/math/commit/dfa49f77c3e69a16edfc40ae1e6fd8d86a2c4b06): weighted layout supplies a finite incidence chart; here detaching an overlap has an exact local generating-function price rather than a continuous area constraint.
- [Square-sum tripartition and graph centers](https://github.com/eliottcassidy2000/math/commit/39f6466a0a4ec6bfcb9bb4a7eba6e6794cb5f4f7): its independent odd-residue components show why one must count surviving sets rather than edges alone. The hypergraph theorem gives a coefficientwise overlap budget when edges may be freely reassigned, not an optimum for the fixed square-sum graph.
- [March MacLane/Postnikov/Burnside tower comparison](https://github.com/eliottcassidy2000/math/commit/69d97f444008ec3908442237fe04b227d75a5f75): its exploratory layer-by-layer obstruction theme gets a concrete example here: the first two incidence excesses force a pair then a three-edge chain, and every comparison yields a positive polynomial factor. No asserted equivalence of those towers.

Scope: exact small-incidence-deficit theorem for monomial quotients in any characteristic; not a proof of the strong Fröberg conjecture, nor an attack-cost claim.
