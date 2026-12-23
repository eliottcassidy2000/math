# A single low-harmonic threshold can realize any stable-set relaxation

The [branching junction tree obstruction](https://github.com/eliottcassidy2000/math/commit/69fc82501e9f65ae8910370ccf2348299024953e) left a question: can a numerical divisor downset, rather than an arbitrarily chosen clique family, express the same odd-cycle obstruction? Yes, even one scalar frequency cutoff suffices. The construction is a pure rational-function/tensor geometry result.

**Theorem.** For every finite graph H with at least two vertices, there exist squarefree N and K such that a coordinate projection of a zero-face of the rational-gray functions on Z/N with first K−1 Fourier modes zero is exactly the clique-inequality relaxation of the stable-set polytope of H. The corresponding projection of binary members is exactly the stable sets. In particular choosing C5 gives an explicit structural reason why some numerical divisor downsets fail integrality, not just arbitrary branching clique systems.

## Select the period weights

Make one central coordinate for each nonedge of H, plus dummy central coordinates until the total C is strictly greater than twice the maximum nonedge degree s_i. Take C≥1. Each vertex i gets one private coordinate. Choose C distinct odd central primes in [B,cB] for fixed c large enough (Bertrand's postulate suffices, using disjoint dyadic subintervals). For private coordinate i choose a distinct odd prime in [B^(C−s_i+1/4), c' B^(C−s_i+1/4)], with c' fixed depending on the vertex count, again using disjoint dyadic subintervals for repeated exponents. For sufficiently large B all coordinates are distinct primes.

Let N be their product, T=B^(C+1/2), K=floor(N/T). For sufficiently large B, K≥2 and the ratio N/K lies between T and 2T. The rational low-harmonic constraint allows precisely divisor periods d≤N/K (plus constants), as in the junction-path proof.

The allowed coordinate subsets are exactly:
* any subset of central coordinates;
* one private coordinate i together with at most s_i central coordinates;
* no subset containing two private coordinates.

Indeed central products are ≤c^C B^C<T. A private plus s_i central primes has size O(B^(C+1/4))<T; one additional central coordinate costs at least B^(C+5/4)>2T. Two private coordinates cost ≥B^(2C−s_i−s_j+1/2)>2T because C>2max s_i. The graph-specific separators are not uniquely selected by this cutoff: all central subsets of the permitted cardinality occur. The next polynomial argument is what prevents these extra cliques from dissolving the obstruction.

## Restriction to the named Boolean subcube

For each prime residue coordinate select two labels, called 0,1. Restrict the allowed period-sum space to this subcube. Any such function has form central function plus Σ_i x_i h_i(c), where h_i is a multilinear Boolean polynomial in central bits of degree at most s_i. This is because a term involving private bit i depends on at most s_i central bits and no other private bit.

As in the star construction, let S_i be the nonedge variables incident to i; require opposite bit patterns at the two ends of each nonedge. Define a zero-face of the original gray cube by requiring f=0 on the chosen subcube whenever all x=0, and whenever only x_i=1 but c fails its pattern a_i on S_i. The first removes the central baseline on that subcube. The second forces h_i to be supported on one pattern of its s_i designated central bits. Therefore

h_i(c)=1_(c|S_i=a_i) · g_i(c outside S_i).

Since the two factors involve disjoint variables, multilinear degree of a nonzero product equals s_i+degree(g_i). The degree cap forces g_i constant, say w_i; the zero case also has this form. This is the exact reason that the excess allowed period cliques are harmless.

The resulting subcube function is Σ_i w_i 1_(E_i), with E_i the private activation and its named separator pattern, whose compatible activated sets are exactly cliques of H. Thus the gray restrictions yield exactly the clique inequalities, and binary restrictions yield stable-set indicator vectors. Conversely for any admissible w, extend from the Boolean subcube to all residues by assigning each prime residue a logical bit (chosen labels map to their designated values) and using the same weighted cylinders. Each uses an allowed period of one private and s_i central coordinates, and the resulting full function stays in [0,1]. For rational w, the extension is rational and all required harmonics vanish. Binary w yields a binary extension. Taking closures gives the real clique relaxation as well.

Consequently this coordinate projection of a face exactly realizes the stable-set relaxation; no assertion that the full face is one-to-one is needed. For H=C5, five central primes of scale B and five private primes of scale B^(13/4) (C=5,s_i=2) suffice. All five weights 1/2 are feasible, yet their sum 5/2 exceeds the binary stable-set bound 2. This is an explicit numerical-layer compatibility obstruction, not a mere arbitrary join-tree analogy.

Roots: Mac Lane pentagon and clique compatibility, 1/8 multiplication wedge's ordered size budget, and F=U+S divisor-board readout. Connects to the user's arithmetic tensor geometry/computational resource viewpoint: a family of low Fourier constraints can carry the combinatorics of any graph's stable-set relaxation. No assertion is made that actual primes realize those exact vanishings.
