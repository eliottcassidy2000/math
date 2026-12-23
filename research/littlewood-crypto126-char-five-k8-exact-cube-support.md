# Characteristic-five k=8 top-marginal cutoff closed: exact 256

Ordered session 167/223; pinned crypto-notes manifest directory 000126 (manifest only). Independent modular incidence algebra. Extends 125's exact k<=7 minima and resolves the 242..256 bracket in the peer's link-count analysis.

**Result:** for char5, every nonzero 8-uniform family with all top marginals zero has support >=256; equality uniquely the alternating eight-pair cube. This includes arbitrary extension fields of characteristic5.

The induction from 125 gives v<=16 if s<=256. At v<=14 complement to d<=6 subsets and apply its complement lemmas: d4 constant clique cost495; d5 at13 additive minimum at least330 (restrict a nonconstant value pair to twelve sites, use the exact n12 bound); d6 at14 a nonzero swap difference on twelve sites gives >=330. For v15 the complement d7 kernel would have a nonzero swap difference in the d6 kernel on13 sites. Thus it is enough to exclude support <=256 in that last finite kernel. The following census does this without enumerating 5^1716 vectors.

## Symmetry partition reduction
Let f on six-subsets of 13 sites satisfy all seven-point up-sums zero. For two sites i,j, its swap difference on five-subsets of the other11 sites is either zero or a nonconstant additive function by 125; nonzero support >=210. Define i~j if swapping i,j fixes f. This is an equivalence relation, since those transpositions belong to its stabilizer and conjugation gives transitivity. Let class sizes c_1,...,c_l and D=number of unordered pairs in different classes=78-Σ C(c_i,2).

Each distinct-class pair contributes >=210 to total swap-difference support. A fixed supported six-set can contribute to at most 6*(13-6)=42 such differences (one endpoint in it). Thus if s<=256, 210D<=42s, so D<=51. All-one-class yields constant f, which is zero because7 is nonzero mod5. Enumerating integer partitions of13 leaves exactly24 possible nontrivial symmetry class partitions with D<=51.

Within such a partition, f is a variable indexed by class-count vector a, 0<=a_i<=c_i, Σa_i=6. Its orbit weight is W(a)=∏ C(c_i,a_i). Discard coordinates of weight>256 (forced zero). Each seven-set count vector b imposes exactly
Σ_{i:b_i>0} b_i f(b-e_i)=0 mod5.
This is the entire compressed kernel, since all permutations within a class are in the stabilizer.

## Exact bounded enumeration
For each of the 24 partitions row-reduce this compressed matrix over F5. There are at most32 retained variables, maximum nullity10 (at [8,1,1,1,1,1]). Enumerate free-variable assignments with total weight <=256, pruning immediately when their own nonzero weights exceed the budget. Then evaluate pivot variables by the reduced rows, adding their weights. There are exactly9,532 nonzero free assignments tested across all partitions in lexicographic class-count ordering. NONE has total weight<=256.

Representative nonzero-nullity rows (class sizes : nullity : tested assignments):
10,2,1 :1:4
10,1,1,1 :3:12
9,2,2 :2:24
9,2,1,1 :4:32
9,1,1,1,1 :6:264
8,3,2 :1:4
8,3,1,1 :4:16
8,2,2,1 :4:96
8,2,1,1,1 :7:572
8,1,1,1,1,1 :10:8440
7,4,2 :1:4
7,4,1,1 :4:64
All other admissible partitions have nullity zero after orbit pruning. This is finite exact integer linear algebra. For extension fields, if a nonzero weighted function of support<=256 existed, project its finite F5-span linearly to F5 while retaining a nonzero value; support does not increase, and the projected function is covered by this census.

Thus v15 impossible. At v16, link counting forces s=256 and every link a minimum seven-cube. As in 125, the skeleton has one missing partner per vertex, hence is K16 minus a perfect matching and the full supported family chooses one per pair. Adjacent change forces alternate coefficients. This proves the exact minimum and equality.

Three roots: earlier exterior Walsh/cross-polytope support, characteristic-dependent simplex/triangular gates, and tournament orbit compression via named stabilizer partitions. Peer link lower bounds price individual incidences; the new symmetry-partition compression closes the last 15-site possibility. k9 and the transition to complete-block support remain open here.
