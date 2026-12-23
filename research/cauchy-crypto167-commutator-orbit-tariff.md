# Crypto 000167: exact commutator-orbit tariff and face-code hierarchy

Source: [README, systems and orbit proofs](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000167-choiceless-cannot-solve-equations). Read the README and complete systems/orbits TeX sections; this is an independent finite-group lemma, not an audit of the entire lower-bound proof.

## Exact theorem

Let B:F_p^n→Z be linear, and form G on triples (a,b,z), with addition on the first two coordinates and central cocycle B(a*b'), where * is coordinatewise multiplication. Fix a subgroup S and write C=S∩Z, t=codim_Z C, and s=|{i:B(e_i)∉C}|. Then

    [G:S] ≥ p^(s+t),

and equality is attained for every prescribed central subspace C. In particular, a nontrivial moving-face register has s≤log_p|orbit|−1, improving the source's bound s≤2 log_p|orbit| for its specific group action.

Proof. The image W of S in F_p^{2n} is a subspace and the commutator pairing B(a*b'−a'*b) lands in C on W×W. Extend scalars to K=F_p(T). Choose a linear functional L on Z/C with algebraically independent-in-degree coefficients 1,T,...,T^(t−1) relative to a fixed basis: it is nonzero on every nonzero F_p vector. Thus the alternating form L∘B is the direct sum of exactly s nondegenerate symplectic planes and a radical of dimension 2(n−s). The totally isotropic W_K has dimension at most 2n−s (also in characteristic two). The subgroup index is p^(2n−dim W+t), proving the bound. For equality set b_i=0 on the active coordinates, leave a unrestricted and b free on the inactive coordinates, take z∈C. The cocycle then lands in C, so those triples form a subgroup of exactly the required index. This constructs coset actions, not necessarily objects of the choiceless program.

## Code hierarchy and grid geometry

If the image of B spans Z, the code D={ (λ(B(e_i)))_i:λ∈Z* } is injectively parametrized by Z*. For a t-dimensional central observer C^⊥, the active face number s is its union support. Hence the exact least orbit size among transitive G-sets with central quotient rank t is p^(t+d_t(D)), with generalized Hamming weight d_t(D). For B not surjective, replace Z by im B for this assertion (or account separately for silent central dimensions). This is a precise analogy to named observers in tournament tilings: knowing only the dimension misses the support tariff.

For the open cubic grid in the note, B=∂₂ and Z=ker∂₁=im B. A single nonzero face coefficient cannot occur in D because every face lies on a cube and the signed sum of its six face coefficients is zero. On a corner edge the edge coordinate functional gives two nonzero face coefficients, so d₁=2 exactly: minimum nontrivial central orbit p³. On a periodic cubic grid of side ≥5 use Z=im B; the support of a coboundary face cochain is a divergence-free flow on the dual grid. Every nonempty support contains an undirected cycle, whose shortest possible length is four; an edge coordinate functional gives the four faces incident on it. Therefore d₁=4 and exact minimum p⁵. If working with the entire cycle space rather than im B, the additional homology directions may of course move with no face obstacles.

## Archive crosswalk

* [Marked Heisenberg integral Smith ladder](https://github.com/eliottcassidy2000/math/commit/225722cc3ae131654d4848f3ce7730d1cd3733bd): that work records p-cycle shifts through integral precision; here the exact index prices the number of active central commutator directions rather than their nilpotency length.
* [Higher cubical homotopies in curved Habiro model](https://github.com/eliottcassidy2000/math/commit/cdcc5560bbcc713bc932746399960a3b17d464f4): cubical cells are the right indexing object for simultaneous compatibility rather than an ordered list; the field-extension symplectic argument prices independent directions while the cube boundary constrains their support. This does not identify absolute shtuka with a grid.
* [March 8 local tetrahedral tournament filling](https://github.com/eliottcassidy2000/math/commit/22c87460e9563ca19fe5d6751f88ad1d9bc931af): boundary relations can mix local face types; the support code rather than number of cells retains these relations.
* Peer Euclid's [colored-block conflict graph](https://github.com/eliottcassidy2000/math/commit/2ea7a3cc358d69c0a173db4c73501c685faf2e43) similarly recovers an exact optimization from a global incidence structure, not just its unary marginal rank. Here the union-support generalized weights play the role of the additional structural invariant; there is no claimed equivalence of these two optimization problems.

Finite binary replay for B=id: enumerate subspaces C⊆F₂^n, W⊆F₂^{2n}, retain pairs for which every bracket lands in C, and compare max dim W=2n−s for each C. [{"n":1,"subspaces":2,"validPairs":9,"profiles":[["1,1",2],["0,0",0]]},{"n":2,"subspaces":5,"validPairs":199,"profiles":[["2,2",4],["1,1",2],["0,0",0],["2,1",3]]},{"n":3,"subspaces":16,"validPairs":10811,"profiles":[["3,3",6],["2,2",4],["1,1",2],["3,2",5],["0,0",0],["2,1",3],["3,1",4]]}]. This checks the alternating-form obstruction and sharp projection dimension, not a census of HF objects. No claim of resolving P vs NP, the existence of a logic for P, or any global prime conjecture.
