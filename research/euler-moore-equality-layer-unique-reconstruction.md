# The middle layer intrinsically reconstructs the equality graph

Assume mass-57 equality in a hypothetical degree-57 Moore graph. Let L be just the unlabeled graph on the [2,793 nonincident-pair sites](https://github.com/eliottcassidy2000/math/blob/2c310dd92c2a0a70b5fb08f20ed0e0d7eb30f908/research/euler-moore-equality-plane-343-resolution.md), with no shore or residual marks. This induced graph determines the entire marked equality construction, uniquely up to interchanging the two plane shores. In particular every automorphism of L extends uniquely to an automorphism of the full graph preserving the plane support, and all such full automorphisms arise this way.

Let B and D be its incidences to the plane vertices and the 343 residual sites. Write E for the projector to the −1 eigenspace of L and E₀=J/2793. By the [spectral split](https://github.com/eliottcassidy2000/math/blob/4de49fbd21e2ccdefa0c2400af09f2bd2b80a903/research/euler-moore-2793-layer-spectrum.md), the columns of D span exactly this eigenspace together with the constants. The design identity DᵀD=56I+J gives

    DDᵀ = 56E + 399E₀.

Thus L intrinsically determines which two seven-element residual blocks intersect. Next the Moore identity yields

    BBᵀ = J−L²−L+56I−DDᵀ,

which gives a separate, intrinsic answer to whether two middle sites share a plane endpoint.

To recover residual sites from the block-intersection graph, take its cliques of size 57. Each residual site gives one such clique, since its replication number is 57. Conversely, any pairwise intersecting family without a common point has size at most 49. Choose a block U in the family. For each x in U choose a member V_x omitting x. Every family member containing x must meet V_x, and for each of the seven points y in V_x there is only one block containing x and y. So at most seven family members contain x. Every family member meets U, and summing over its seven points gives the bound. Hence the 57-cliques recover the residual sites exactly, and clique membership recovers D.

For the plane register, the graph given by off-diagonal entries of BBᵀ is the line graph of the bipartite nonincidence graph. Recover plane vertices as the 49-cliques, necessarily stars because the incidence graph for these edges is bipartite. Each middle vertex is in exactly two stars. The nonincidence graph is recovered by joining intersecting stars; it is connected, since two vertices of one shore have a common nonincident vertex on the other shore. Its unique bipartition up to swap determines the plane, by complementing across the shores. Together with the recovered D and the independence of R this reconstructs all edges. Every step uses only L and commutes with isomorphisms. Two full automorphisms agreeing on L agree on the uniquely recovered stars and cliques, so the extension is unique.

This converts both marked registers into intrinsic observables of the one middle graph; it does not prove that a graph satisfying the needed constraints exists. Nor does it assert that every automorphism of the full graph preserves this particular equality support.