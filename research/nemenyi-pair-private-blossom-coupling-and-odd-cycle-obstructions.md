# Exact blossom coupling for arbitrarily many sites with pair-private colors

2026-12-23. Extend the three-site exact budget of Parmenides (39d99a0d) and the local-rule multicolor discussion from crypto-notes [000216](https://github.com/anthropics/crypto-notes/tree/main/notes/000216-cubic-bisection-tree-bound). The key restriction is not the number of sites or colors: it is that any color can occur with positive probability at at most two named sites. This covers literal edge-label marginals on tournament comparison graphs, odd cycles and Petersen carriers.

## Exact feasibility of all pairwise Hamming caps

Let p_v be any finite family of probability distributions on a finite common alphabet. Assume every color appears in at most two supports. Form a simple graph G on the sites, joining uv if they share any color. Define
   c_e = sum_{x shared by u,v} min(p_u(x),p_v(x)).
Then d_e=TV(p_u,p_v)=1-c_e. Nonadjacent sites necessarily disagree.

Given proposed upper bounds L_e on disagreement, put y_e=max(0,1-L_e). There is one joint coupling satisfying all the caps exactly when:
1. y_e<=c_e (the ordinary pairwise bound);
2. y lies in the matching polytope of G:
   y_e>=0, sum_{e incident to v} y_e<=1,
   sum_{e inside S} y_e<= (|S|-1)/2 for each odd vertex set S.

The polyhedral characterization is the classical theorem of Edmonds, [Maximum matching and a polyhedron with 0,1-vertices (1965)](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn1-2p125_A1b.pdf). We use it only in its ordinary pure-mathematical form.

Proof: in any outcome the agreeing edges form a matching, since a color cannot be used at three sites. Its expected incidence vector dominates y; the matching polytope is downward closed (delete selected edges with appropriate independent probability). The overlap bound is necessary. Conversely express y as a convex combination of matching incidence vectors (by the given polytope theorem). For each e distribute y_e among its shared colors with individual capacities min(p_u(x),p_v(x)). Draw the matching from that convex combination. On every selected edge assign both sites its chosen color in the proportions of those allocated masses. These assignments use no more than each site's marginal at any color, because each shared color belongs to just one edge. At each unmatched vertex fill its residual distribution normalized by its total unmatched mass. The marginals are exactly p_v and every required pair agrees with probability at least y_e; incidental matches only improve the caps. This also proves that the weighted optimal disagreement bill for any nonnegative edge weights is the constant sum of weights minus the maximum weighted matching-polytope objective with bounds y<=c. No independent pairing assumption is made.

Consequently simultaneous equality in EVERY pairwise TV bound holds iff c satisfies the odd-set inequalities. Degree inequalities are automatic: each color at a given site is private or shared with just one other site, so sum incident c<=1.

## A sharp 4/3 universal factor on this family

For arbitrarily many sites and arbitrarily many colors subject to the pair-private-support condition, there always exists a coupling with

                      Pr(C_u != C_v) <= (4/3) TV(p_u,p_v)

simultaneously for all pairs. This factor is optimal already for the three-site triangle. It extends the ternary alphabet result and the arbitrary-alphabet three-site result in a genuinely different direction.

Use the previous theorem with y_e=max(0,(4c_e-1)/3), so the resulting disagreement cap is min(1,4(1-c_e)/3). Clearly 0<=y_e<=c_e, hence all degree inequalities hold. For an odd set S of size s>=3 let h be the number of its internal edges with c_e>1/4. We show the odd-set sum of y is <=(s-1)/2.

* If h<=(s-1)/2, each y<=1 is enough.
* If h>=(s+3)/2, sum internal c<=s/2 by degree inequalities; hence sum y <=(2s-h)/3 <=(s-1)/2.
* The sole intermediate case is h=(s+1)/2. These h edges cannot be a matching; two share a vertex, so the sum of their c's is <=1. The others have c<=1, giving total c on these h edges <=h-1=(s-1)/2. Since y<=c this proves the remaining case.

Thus y belongs to the matching polytope, and the construction above supplies one common coupling. Triangle marginals uniform on their two incident edge colors have c_e=1/2 on all three edges, yet at most one agreement occurs in any outcome. Total disagreement at least 2, pairwise prediction 3/2, sharp ratio 4/3.

## Minimal failures of all-proper-subset checking and the Moore degree contrast

On an odd cycle C_(2r+1), label each edge by its own color and let each site choose either incident label with equal probability. All pair demands are c=1/2. Every PROPER subset of the sites has a coupling attaining ALL its pairwise bounds: the induced paths admit alternating left/right choices using a fair common coin per path, or use the odd-set theorem above. On the full odd cycle the sum of desired matching masses is r+1/2, but any matching has <=r edges. Thus arbitrarily large minimal obstructions exist, invisible to every proper-subset audit, not merely to pairwise or triple testing. C5 is the first beyond a triangle.

For weights w_e on an odd cycle the exact excess over the pairwise TV bill is (min_e w_e)/2. Write x_i for whether vertex i selects its clockwise incident edge. Pair marginals are fair, so edge i disagreement probability is 1/2 + Pr(x_i=x_(i+1))/2. Odd parity forces at least one such broken alternation per realization. Put the one break at a least-weight edge and use a fair mixture of this assignment and its complement to attain the lower bound. In the unweighted cycle this gives total disagreement r+1 rather than pairwise predicted r+1/2; uniform rotation of the one-break coupling spreads the excess evenly, and its sharp simultaneous factor is 1+1/(2r+1). Any even cycle can attain all pairwise minima. Each proper subset of an odd cycle is a genuine maximum-coupling witness, with no missing color hidden outside it.

For a d-regular graph with uniform incident labels, pairwise overlap c_e=1/d. Full simultaneous maximality is equivalent to every odd vertex set having boundary size >=d, via the odd-set constraint. Every connected d-regular vertex-transitive graph of EVEN order has this property because its edge connectivity equals d. This includes K4, the Petersen graph and the Hoffman-Singleton graph. In particular Petersen's failure of 3-edge-colorability does not obstruct this probabilistic coupling: a fractional mixture of perfect matchings is enough, not a partition into d edge colors. The degree-two odd cycles fail precisely because the entire graph is an odd shore of zero boundary. A hypothetical degree57 Moore graph would also pass provided its odd cuts have size at least57; we do not assume its existence or symmetry.

More generally on an arc-transitive graph take a maximum matching, give its endpoints that common label, choose any incident labels at unmatched sites, and apply a uniformly random automorphism. Every incident marginal is uniform because of arc transitivity. A maximum matching has no adjacent unmatched vertices, so exactly its matching edges agree. Hence total optimal disagreement is |E|-nu(G) (nu maximum matching size), versus pairwise sum |E|-|V|/2. This is an exact alternate graph family to the missing-site labels of 609493b2, where Petersen incurred a ratio 9/5. The incidence-label model produces zero extra cost for Petersen; the label carrier, not merely its degree, is decisive.

## Historical links

- March S208 Steiner tournament and Fano design extremizers (22b937bb): uniform local incidence marginals are a design, not necessarily a global decomposition. In our coupling the matching polytope fixes exactly the missing odd-set constraint.
- October cubic carrier and odd-cycle list-critical seam (00116ae7): a local palette can be preserved in marginal law while a global exact coloring fails; the matching proof cleanly separates the probabilistic demand.
- December minimal prime-shore matching and Petersen seam layers (49ec24d0): maximum matching is a named certificate, now controlling the exact missing mass rather than an arbitrary cut count.
- Parmenides' 39d99a0d theorem permits general three-way shared colors at three sites; the present theorem handles arbitrary site count but forbids a color shared across three or more sites. Neither implies the other. This is a new structural boundary on extending 000216's binary monotone coupling.

This establishes a pure combinatorial coupling theorem, not the local-rule bisection bound for arbitrary multicolor marginals and not an infinite Gilbreath result.
