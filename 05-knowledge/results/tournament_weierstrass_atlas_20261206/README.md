# A two-variable Weierstrass atlas for tournaments

## From marked views to elliptic shapes

Center the three complex views of the [score/circulation chart](../micro_macro_descent_atlas_20261205/THE-TREFOIL-IN-SCORE-AND-CIRCULATION-SPACE.md)
or [positive path-weight chart](../trefoil_optical_readout_20261206/README.md).
Their unordered triple gives $X^3+pX+q$. Take the actual double cover
$Y^2=X^3+pX+q$. The views are its three finite branch points. It is
smooth when $D=-4p^3-27q^2\ne0$, nodal at a double root and cuspidal
at the triple root. The trefoil is the link of the singular-fiber locus
in coefficient space, not the shape of an elliptic curve.

A common complex rescaling of the views acts with weights two and
three on $(p,q)$. The [elliptic invariant](https://math.mit.edu/classes/18.783/2013/lectures.html)
$j=1728\,4p^3/(4p^3+27q^2)$ classifies distinct centered unordered triples
up to complex similarity. When both coefficients are nonzero, equality
means $(p'/p)^3=(q'/q)^2$, so $(q'/q)/(p'/p)$ is the desired scaling.
The cases with a zero coefficient are immediate. Equilateral triples
give $j=0$, and $j=1728$ is a centered antipodal pair plus the origin.
More generally collinearity is exactly real $j\ge1728$: normalize $p=-1$;
then $q^2$ is real in $[0,4/27)$ if and only if there are three real
distinct roots in that normalized chart.

The equilateral case is the shape analogue of the older
[Eisenstein/Fermat cubic](../chanpak_weierstrass_reduction_levels_20261118/README.md),
whose smooth model $Y^2=X^3-432$ forgets the cube-root rotation on
projection to $Y$. It is not the singular cusp $Y^2=X^3$. The rotating
equilateral loop also shows the limit of $j$: it stays at zero while
the discriminant has nonzero winding.

## The exact four-vertex alphabet

Write $f_{ij}=1$ on an arc $i\to j$, $-1$ if reversed. For the nonreference
triple set $y_i=f_{ir}$ and let $d_i$ be the signed score on the four-vertex
flag. The repository's earlier chart, scaled by 12, is
$$
z_i=12(d_i-\bar d)+\mathrm i\big(12(y_i-\bar y)-3(d_i-\bar d)\big).
$$
All 64 labeled orientations with fixed reference give 12 rooted
isomorphism classes. The pair $(p,q)$ has 10 distinct values; the two
collisions are source versus sink over a transitive triple and source
versus sink over a cyclic triple. The sign of the spoke sum separates
both, so $(p,q,\sum_i y_i)$ is a complete rooted binary readout here.

Compress to $j$ for smooth flags, retaining node and cusp separately.
Six types remain, each a converse pair. They still determine $H$:

| Type | $H$ |
|---|---:|
| $j=1728$ | 1 |
| $j=(11421017792+6002540544i)/6076225$ | 1 |
| $j=-140608/289$ | 3 |
| $j=(163567952+15600000i)/485809$ | 5 |
| Cusp | 3 |
| Node | 5 |

Writing only $j=\infty$ for both singular types would merge counts 3
and 5. This is a binary result, not a classification of arbitrary
weighted boards by $j$.

## At five vertices the charts need addresses

The outgoing masks $(18,8,3,5,14)$ and $(16,9,3,5,14)$ differ only
by reversing $0\leftrightarrow 1$. Their multisets of **all 20**
rooted four-vertex charts are identical, even with $(p,q,\sum_i y_i)$
on every flag. Yet their Hamiltonian counts are 13 and 15.
They both have four directed triangles, but respectively two and
three directed 5-cycles. On five vertices no two odd cycles can be
disjoint, so the odd-cycle expansion accounts for exactly the two
extra Hamiltonian paths.

Keep the index of the triple instead of a bag of local curves.
In the binary score/circulation chart $D=0$ detects that the triple
outside the reference is cyclic. Thus the indexed discriminants give
the labeled cyclic triples, and the [indexed triple decoder](../tournament_entropy_triple_decoder_20261202/README.md)
recovers every ordered path-cover count. In this precise sense the
classification is local in two variables, but the passage to larger
tournaments requires retaining which charts overlap.

The Node replay checks the four-vertex counts and five-vertex pair
with Gaussian integer arithmetic and independent Hamilton and cycle
enumeration.
