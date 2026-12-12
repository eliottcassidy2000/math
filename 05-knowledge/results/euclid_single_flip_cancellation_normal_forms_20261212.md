# A normal form for single-flip tournament cancellation

This continues [Nemenyi's finite-abelian cancellation theorem](https://github.com/eliottcassidy2000/math/commit/05d3abbef266c7c09c9715428c68ba29c588be01), in its uniform-on-each-cycle slice. Fix the marked support of one q-block, q>=2, with n=q+1 cycles. Unlike a fixed-height slice, allow the nonnegative integral cycle heights h_i to vary independently. Work in the full signed lattice but require nonnegative rational feasibility.

**Result.** Every demand in the slice is uniquely an integrally fillable demand plus either zero or one of q-1 primitive holes. This is stronger than a label law: it gives a unique additive remainder, and an exact small multiplication table for all remainders. The primitive holes are also exactly the minimal generators of the interior as an additive ideal.

## Coordinates and proof

Write z_i for Nemenyi's matched-cycle parameter, and w_i=h_i-z_i for its complementary slack. The rationally fillable signed-lattice semigroup is

    S_q = {(z,w)>=0 : all z_i = r/q mod 1, all w_i = -r/q mod 1
                       for one r in {0,...,q-1}}.

Indeed, the signed half-color differences are integers u_j, and solving the color equations gives z_i=(sum_j u_j)/q-u_i. Conversely, z with the stated common fractional part yields integral u_j=sum_{i!=j}z_i because there are q summands. Nonnegative slacks and h_i=z_i+w_i integral express feasibility. Thus these coordinates lose no margin information in this uniform slice.

Let a_i and b_i be unit increments on z_i and w_i. The filled demands are the free monoid on these 2n generators. For 1<=r<q let H_r have z_i=r/q and w_i=1-r/q for every i. Take the integer parts of all coordinates. The residual vector is zero when r=0 and H_r otherwise. This proves uniqueness. Each H_r is indecomposable: a nonzero integral summand cannot fit into its coordinates, and a sum of two nonintegral summands has height at least two on every cycle. Hence the Hilbert basis is exactly 2n+q-1 elements.

Put A=sum_i a_i and B=sum_i b_i. Straight coordinate addition gives the entire carry table:

    H_r+H_s = B+H_(r+s)       if r+s<q;
              A+B             if r+s=q;
              A+H_(r+s-q)      if r+s>q.

Reducing such pairs terminates, and the remainder is the unique one above. These q(q-1)/2 unordered pair relations form a minimum-size presentation on the Hilbert basis. To see the lower bound, fix k=r+s between 2 and 2q-2. The element H_r+H_s has height two on each cycle. Its fiber consists of all H_r' + H_s' with r'+s'=k and a single normal form with at most one hole. Any two distinct factorizations in this fiber have disjoint supports: two pairs sharing a hole agree, and the normal form's hole (if any) is neither member of any pair. No relation of strictly smaller degree can move between these factorizations: using it would leave a common factor. Consequently each such fiber with v factorizations needs at least v-1 distinct relations of its own degree. Summing over k gives exactly the stated count.

## Interior and the Veronese dictionary

Interior means all z_i,w_i>0. In every nonzero sector, H_r is coordinatewise the smallest member. In sector zero, an interior point has every coordinate at least one, and subtracting any H_r leaves a point of S_q. No H_r can be obtained from any other H_s by adding a point of S_q, since increasing one of r/q and 1-r/q decreases the other. Thus the interior additive ideal has precisely q-1 minimal generators. In particular it is one translate of the whole semigroup exactly at q=2.

The same carry table appears among degree-q monomials U^r V^(q-r) in two variables: U^q and V^q play A and B. At the level of monoid algebras it is the q-th Veronese algebra after base change sending U^q to the product of all a_i variables and V^q to the product of all b_i variables. The normal form proves the resulting algebra is free of rank q over the polynomial algebra of filled demands. With a variable t counting total cycle height, its Hilbert series is

    (1 + (q-1)t^(q+1)) / (1-t)^(2(q+1)).

Independent blocks give direct products of these semigroups. With G the realized group, there is then exactly one remainder per element of G, obtained by picking the corresponding H_r separately in each block. Although cancellation is additive mod G, the coordinates record where its carries go. This concerns the explicit marked uniform-cycle slice, not arbitrary margins in the original tournament problem.
