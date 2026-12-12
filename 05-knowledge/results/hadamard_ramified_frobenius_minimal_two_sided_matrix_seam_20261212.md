# Ramified Frobenius needs a square two-sided integral seam

Let A=Z_p[pi] be the integer ring of a totally ramified p-adic field of degree e, with Eisenstein polynomial f for pi. Write B=A/p, and G={}_1 B_F for the Frobenius graph viewed as a bimodule: left multiplication is ordinary, right multiplication by b means multiplication by b^p. Thus G has e scalar coordinates. A flat integral comparison means a finite Z_p-free A-bimodule L with commuting left and right actions; G may be a quotient or even just a subquotient of L/pL.

**Sharp bound.** Every such comparison has Z_p-rank at least e^2. The full comparison A tensor_{Z_p} A has rank e^2 and works. This holds for every e, including e>p where Frobenius need not kill the uniformizer in B. For the golden quadratic at 5, exactly four integral coordinates are needed in this model, even if the special-fibre reader requires only two. The theorem is a local test for a definition of absolute shtuka, not a construction of an absolute shtuka.

## Factor criterion: the seam sees distance to all generic eigenvalues

More generally, suppose the right action on a copy of B is induced by a Z_p-algebra map B -> B sending bar(pi) to bar(t). The least rank of a flat comparison realizing that graph as subquotient is
\[
e\cdot\min\{\deg g: g\text{ a monic divisor of } f\text{ in }A[Y],\qquad
                       g(t)\in pA\}.
\]
The choice of lift t does not matter. To prove the lower bound, if a submodule of L/pL maps onto the graph, first take its preimage in L. It contains pL, has the same rank as L, and reduces onto the submodule, so we may treat the graph as a quotient. Pick an element mapping to 1 in the graph and keep just the integral bimodule it generates. This is cyclic as A[Y]-module, with Y acting by the right pi. As a left A-module it is finite and torsion-free (invert p and then any nonzero scalar of A becomes invertible), hence free by the DVR criterion. Over Frac(A) the cyclic module is Frac(A)[Y]/g for a monic divisor of f. The coefficients of g are integral and are in Frac(A), so lie in A. Monic division and the absence of torsion identify the integral cyclic module with A[Y]/g. Evaluation at bar(t) on its special fibre forces g(t) in pA. Conversely A[Y]/g itself is the desired comparison, with the graph quotient given by evaluation. See the [DVR freeness criterion](https://stacks.math.columbia.edu/tag/0AUW).

For Frobenius take t=pi^p. Normalize the extended valuation by v(pi)=1, so v(p)=e. Every conjugate rho of pi has valuation 1. As v(pi^p)>1, each factor pi^p-rho has valuation exactly 1. Hence v(g(pi^p))=deg g for every monic divisor g. The evaluation condition therefore forces degree e: no generic branch can be discarded. The full tensor comparison realizes the quotient by a tensor a⊗b mapping to bar(a)*bar(b)^p.

For e>1 this also rules out a graph of a ring endomorphism of A/p^2 that reduces to Frobenius. Any candidate image t of pi has valuation >=2, so f(t) has valuation exactly e, not 2e. The full comparison carries the lift even though a single endomorphism graph has already failed at the next precision.

## Matrix and tournament dictionary

In the monogenic basis, let C be the companion matrix for multiplication by pi. The smallest comparison carries two commuting matrices C⊗I and I⊗C; reduction and the marked quotient send the second action to the p-th power of the first. For f(Y)=Y^e-p, these are row and column shifts on an e-by-e grid, each with a wrap of weight p. The two shifts commute on the grid. Removing one axis loses a return that vanishes modulo p but changes the integral composition. The rank theorem proves this is forced, not a choice of a redundant grid presentation.

At the level of tournament tilings, a binary comparison matrix can be encoded on marked incoming and outgoing ports by orienting each cross pair forward for a 1 and backward for a 0. Place successive copies of the ports in separate layers, and read only the edges in the chosen direction between consecutive layers. Weighted path sums then give ordinary matrix products, and the identity seam is the matching of the intermediate names. For the companion example the support is binary, with the wrap carrying a marked coefficient p; it cannot be replaced by an unweighted observation of the reduction. This dictionary is about marked path transport. It makes no claim that arbitrary matrix operations descend after forgetting seam names, or that ordinary total Hamiltonian-path counting computes arbitrary matrix products.
