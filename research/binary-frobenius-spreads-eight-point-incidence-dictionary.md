# Binary Frobenius spread tomography is an eight-point geometry

This gives a combinatorial companion to [quadratic Frobenius spread recognition and positive certificates](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5b4d0802dac9d46296311cc11f433ab5156612f9/notes/quadratic-mixed-rank-spread-and-sharp-positive-certificate.md) and the [rank-four common-plane gap](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fa6a555d87a1bd13a855b4c52b34eb84c97ec32c/notes/quadratic-mixed-defect-common-planes-gap.md).

## The exact rank-four distribution over F_q

In k^4, the defect-zero planes of an unordered complementary quadratic Frobenius pair form the spread of K-lines for K=F_(q²). Let M=q²+1. For one specified spread S the number of other spreads with j common planes has the following closed formula.

A specified triple of mutually complementary planes lies in T=q(q−1)/2 spreads: normalize to axes and diagonal, then choose a multiplication field in M₂(k), whose normalizer has order 2(q²−1). All those spreads share the same q+1 rational scalar graphs (including the two axes). Two distinct multiplication fields in M₂(k) intersect in k, so two distinct spreads sharing a triple share exactly those q+1 planes. A specified complementary pair has P=q(q−1)T spreads, by counting the |GL₂(k)| graphs complementary to both axes and dividing out the q²−1 choices of third plane per spread. A specified plane has B=q²P spreads, by counting its q⁴ complements and dividing by q². The total number is C=(q²+q+1)B, by counting incidences with all (q²+1)(q²+q+1) rational planes.

Consequently the exact distribution follows by counting shared triples, pairs, and single planes in order:

    N_(q+1) = q(q²+1)(T−1),
    N_2     = binom(M,2)(P−1) − binom(q+1,2) N_(q+1),
    N_1     = M(B−1) − 2N_2 − (q+1)N_(q+1),
    N_0     = C−1−N_(q+1)−N_2−N_1.

The remaining case is S itself, with M common planes. In particular for q=2 the total is **56**, and the counts at 0,1,2,3,5 common planes are **30,15,10,0,1**. Three shared planes already identify the entire binary spread; the possible q+1 intermediate count is absent at q=2.

## The 56 binary spreads are literally triples on eight letters

Invoke the [exceptional identification GL₄(F₂)≅A₈](https://www.math.uwaterloo.ca/~cgodsil/pdfs/fgeom.pdf#page=49). The two nonidentity scalars of each F₄-structure are the generators of a cyclic subgroup of order three acting without fixed nonzero vectors. Conversely any such element has irreducible quadratic minimal polynomial and defines precisely one multiplication field, hence a spread. The centralizer in GL₄(F₂) is GL₂(F₄) of order 180. Thus these elements form the class of size 112, which in A₈ is the class of single 3-cycles (the double-3-cycle class has size 1120). A spread is therefore the support of a 3-cycle, an unordered triple of the eight letters, equivariantly under the named A₈ action.

The stabilizer of the triple is transitive on other triples with fixed intersection size. The counts for intersection sizes 0,1,2 are respectively 10,30,15, distinct. Comparing with the common-plane counts above gives the exact dictionary

    triple intersection size   0   1   2   3
    common rational planes     2   0   1   5

This is not merely a matching census of 56 objects.

## The 35 rational planes are the unordered 4|4 partitions

A specified plane is contained in eight spreads. Their corresponding triples meet pairwise in 0 or 2 letters, never 1. Fix one of those triples. Among the seven others, four are disjoint from it: the other four planes of its spread each occur with the specified plane in one further spread, and those four further spreads are distinct by uniqueness from a triple of planes. Those four disjoint triples lie in the complementary five letters and pairwise meet in two letters. Such a four-family must be the four facets of a single four-set U: two triples sharing a pair can be extended either as a fixed-pair star (at most three triples on five letters) or as facets of their four-element union, and a triple of the second kind rules out every extension of the star using a new letter. Every remaining triple meets each of the four facets of U in an even count. If it met U in k=1,2,3 letters, deleting a letter inside or outside that intersection would exhibit both k−1 and k, impossible. Therefore those remaining four triples are exactly the facets of the complementary four-set.

Thus a plane corresponds to the unordered partition U|Uᶜ, and membership in its eight spreads means exactly that the assigned triple is contained in one half. The map is injective (two different planes cannot lie together in eight spreads), and there are 35 of both kinds. This recovers the full plane/spread incidence without inspecting every matrix. The fact that there are also 56 six-vertex tournament isomorphism classes is not by itself an identification with these spreads.
