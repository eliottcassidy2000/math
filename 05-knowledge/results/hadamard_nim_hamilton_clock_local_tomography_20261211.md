# Optimal fixed local Nim tomography by a Hamilton clock

The seminar's separable and full convolution results distinguish one-step readout from later recoverability. An independent grid of shifts recovers all lanes, but an exactly translation-invariant binary convolution of power-of-two width has at most n distinct temporal steps. Here a single fixed reversible rule recovers the whole tensor in the information-theoretic minimum time. The change is to allow a location-dependent update, without increasing information at any site or requiring a search.

Let n be a power of two, K the Nim field of size 2^n, and (e_0,…,e_(n−1)) the raw binary basis of K. The statement in fact works for any choice of binary basis. For a d-lane board B indexed by [n]^d, its Nim read is the K-valued linear functional Σ B_i ∏ e_(i_l). Bundle the last lane into one K word per site of the other d−1 lanes. There are N=n^(d−1) such words. The resulting read is Σ a_x z_x with a_x equal to the product of the d−1 basis elements at the site's addresses.

**Construction.** Order the sites on the (d−1)-dimensional torus by a Hamilton cycle with neighboring successive sites. This can be done recursively: traverse the first-coordinate strips alternately forward and backward, and take the strips in a Hamilton cycle on the transverse torus. The even number of strips makes the last return adjacent (the one-dimensional base is just the ordinary cyclic order). Let every site read its predecessor on this *same fixed cycle* at each step. This is a synchronous radius-one rule, and its inverse is radius one as well.

The N temporal reads are a circulant (up to reversing an index), corresponding to the observer polynomial A(X)=Σ a_x X^x in cycle order. Since N is a power of two, X^N−1=(X−1)^N in K. The augmentation A(1) equals (Σ e_i)^(d−1)≠0. Therefore the circulant is a unit, giving reconstruction by a single polynomial inverse modulo X^N−1. Every subset of h distinct time reads gives exactly nh independent bits on a uniform board. Fewer than N total reads cannot recover N K-words for any update rule with only one K read per step. No Nim moves or legal-turn graph are claimed to be preserved; the construction concerns the board read under a reversible observation dynamics.

## Classification for any fixed permutation of word sites

For each permutation cycle C of length L_C, take the observer polynomial B_C in that cycle's order. The exact number of independent K-reads available in the first h steps is min(h,deg M), where M is the least common multiple of

    (X^(L_C)−1)/gcd(X^(L_C)−1,B_C).

Indeed the observer's component on C sits in K[X]/(X^(L_C)−1) and has precisely that minimal annihilator. The whole row has the least common multiple as its minimal annihilator. Its first deg M successive shifts are linearly independent; a dependence any earlier would supply a smaller annihilator. If there are two or more site cycles, the unshortened annihilators share X−1, so their least common multiple has degree strictly less than the total number of sites. Thus full tomography by one fixed site permutation requires a single cycle. For a power-of-two board and the present observer, this criterion is also sufficient. In particular under an arbitrary permitted-neighbor graph, optimal recovery by one local site permutation is equivalent to Hamiltonicity.

## How much translation symmetry can be saved?

Assume at least two rotating site coordinates. A radius-one full-recovery site permutation cannot commute with raw translation along even one of those axes. If a site moves along that axis, equivariance forces every site of that strip to do so, making the strip an invariant set. If no site moves along that axis, the axis address is invariant and the permutation again splits. This uses the radius-one nature of the rule.

Radius two is enough to retain exactly the needed axial symmetry. Write the sites as (x,y), with y running through a Hamilton cycle on the transverse torus. Advance y every step, keep x fixed except at the last transverse strip, and there advance x by one cyclic place as well. This is a fixed one-cycle permutation of all sites, commutes with x-translation, and the exceptional step moves distance two in the torus. It still has full temporal tomography. More generally no one-cycle permutation on the sites can commute with a translation subgroup containing two independent full axes: the centralizer of one cycle is cyclic. These locality and symmetry statements make explicit which assumption the construction relaxes from the convolution no-go theorem.

Replay: `03-artifacts/scripts/hadamard_nim_hamilton_clock_tomography_replay_20261211.js` checks Hamilton locality and invertible observer matrices on four dimensions/width cases, up to 64 word sites over GF(256).
