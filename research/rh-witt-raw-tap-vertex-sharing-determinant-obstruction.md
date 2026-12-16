# When independent Witt taps force disjoint cycle witnesses

The [physical rail budget](https://github.com/eliottcassidy2000/math/blob/748bece5ed2846b90341fb9da1e3388b85b34192/research/rh-witt-independent-rail-length-sharp-leading-budget.md) assumes distinct return rails. Here is a restriction on **arbitrary overlapping phase graphs**, under an integer readout, and an explicit reason it fails over a residue ring.

Let a phase-marked unweighted digraph have an acyclic baseline, clock length L≥3, and one independently enabled arc e_i per factor index i. The graph has no antiparallel pairs, so it can be completed to a tournament with the forward-phase convention. Put t=z^L. Suppose with just tap i active the compressed determinant through degree D is 1−c_i t^i over the integers, with c_i>0. Every nontrivial directed simple cycle in this graph uses e_i. No two are disjoint. Expansion of the determinant therefore shows there are exactly c_i such cycles, all of degree i among degrees ≤D.

Now suppose for taps i,j with i+j≤D the graph with precisely those two enabled realizes the product of their singleton determinants through degree D over the integers. At degree i+j, let X be the number of pairs of disjoint singleton cycles of degrees i,j, and Y the number of simple cycles of degree i+j using both taps. The mixed coefficient is exactly X−Y. There are no other cycle collections: the acyclic baseline forces each cycle to use a tap, and an edge cannot repeat in a determinant permutation. There are no one-tap cycles of degree i+j by the singleton condition. Hence
    c_i c_j = X−Y,   X≤c_i c_j,   Y≥0.
Equality forces all pairs to be disjoint and Y=0. The same proof applies if only the singleton counts and the one mixed coefficient are required to be exact.

In particular for any set of indices with pair sums at most D, one may take one singleton cycle per index, and they are pairwise vertex-disjoint. Already with i=1,2,…,floor(D/2), this requires L floor(D/2)(floor(D/2)+1)/2 vertices. With the high taps i=M,2M,…,qM, q=floor((D+M)/(2M)), the same argument gives L M q(q+1)/2. Thus the quadratic leading constant of the independent high-tap rail model is also forced in any *integer-faithful* overlapping phase graph with these singleton and pair guarantees. This is not a restriction on converting factor data into ordinary coefficients before graph construction.

## A two-tap modulus-two escape

Congruence alone does not force disjointness. For any distinct degrees i,j≥2 and L≥3, take vertices a,c of phase 0, b,d of phase 1, and a central phase-zero vertex x. The optional arcs are a→b and c→d. The baseline has exactly these paths (interiors all private), oriented left to right:
    b→x: length L−1;   d→x: length L−1;
    x→a: length (i−1)L;   x→c: length (j−1)L;
    b→c: length jL−1, avoiding x.
There are no other baseline arcs; it is acyclic. With one tap on there is exactly one simple cycle, of length Li or Lj, both through x. With both on there is one additional simple cycle, namely a→b→c→d→x→a with the listed paths inserted. Its length is L(i+j). The alternative using x on both cross paths repeats x and cannot contribute a simple cycle. No pair of cycles is disjoint. Thus the determinant is
    1−t^i−t^j−t^(i+j),
which equals (1−t^i)(1−t^j) modulo 2. In particular take even i,j to obtain actual ghost-invisible factors in characteristic two. This example is an overlap witness, not a size improvement: the private cross path costs vertices. It shows why the integer-faithful lower bound cannot simply be imported into the modular setting. A modular sharing construction would have to exploit mixed cycles rather than pretend they do not exist.

The distinction matches the [8×8 Sudoku report algebra](https://github.com/eliottcassidy2000/math/blob/1bff59c1e144898e5ad23fa24e2044d002ef0760/research/sudoku-tournament-20-32-52-64-one-mark-multiplication.md): the mixed read can change after changing the coefficient ring. This result does not bound the global spectral height of Le Blanc's tensors.
