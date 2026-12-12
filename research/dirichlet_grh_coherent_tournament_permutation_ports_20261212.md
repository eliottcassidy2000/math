# Dirichlet GRH as coherent cross-shore discrepancy

This is an exact representation of the Dirichlet part of [the Riemann hypotheses docket](https://github.com/eliottcassidy2000/each-problem/tree/main/riemann-hypotheses), not a new proof or a claim about arbitrary automorphic or Artin L-functions. It is an unweighted, one-arc alternative to the [weighted relay transfer](https://github.com/eliottcassidy2000/math/blob/8edf8e12dba2924e07e02605ac1b9c668a111155/05-knowledge/results/dirichlet_grh_tournament_character_relay_20261208/README.md) and differs from the [Paley score tower](https://github.com/eliottcassidy2000/translations/blob/ab402e6336edb7cb1b98e372ce9dcbb833f1c883/dirichlet-grh/paley-score-tower.md) in what can be forgotten. In this chart the whole unlabelled tournament can forget all residue data, not just the individual vertex scores.

## One unweighted tournament, two incompatible ways of reading it

Fix q and put G=(Z/q)^×, g=|G|, with one left shore L indexed by G and one right shore R_p indexed by G for each prime p≤X coprime to q. The rule on L×R_p is a permutation: L_u→R_{p,v} iff v=pu, with every other cross arc pointing back. Use any fixed orientation within L, order the prime blocks transitively, and use the same internal tournament in each block, transported by u↦pu. Let J be the all-one g×g matrix and P_p the permutation matrix, so the signed cross block of p is B_p=2P_p−J. Put M=π(X;q,units).

* The physical cross rectangle B is the horizontal concatenation of the B_p. Its row Gram matrix is
  ```
  BBᵀ = M[4I+(g−4)J].
  ```
  It has no residue information. More strongly, reindexing each right block by R_{p,pu}↦R_{p,u} turns the **whole tournament** into the same board for any sequence of M unit residues. Left labels and block order can even be left fixed. If regularity is desired, [double each vertex with opposite ports and add an apex](https://github.com/eliottcassidy2000/math/blob/3beb0f258616a31e2c22c8c6d726a58f5daa4100/research/paired_cyclic_regular_towers_recover_countable_tournaments_20261212.md). The positive ports contain the original marks and the doubled unlabelled board still depends only on M and q.
* Now **register equal residue labels across different blocks** before reading. For f on G, feed the same f into every block. The unnormalized contraction is
  ```
  C = Σ_p B_p = 2Σ_p P_p − MJ.
  ```
  It is a convolution operator. On a nonprincipal character χ its eigenvalue is 2Σ_{p≤X}χ(p); the input block copying was not divided by √M. Its nonconstant norm is therefore exactly 2 max_{χ≠1}|Σ χ(p)|. Keep M as a separate scalar for the principal mode.

This is a reversible registered read: with C and M, the number of primes in residue a is (C_{1,a}+M)/2. Conversely, those counts determine the whole contraction. The graph has a sharp hostile example even at q=5: an artificial list of M residues all equal to 1 has norm 2M on nonconstants; if 4 divides M, a list repeating the four classes equally has norm zero. Both lists give isomorphic unlabelled tournaments and identical row Gram matrices. This is an information-loss example, not a claim either list is made of primes.

## Analytic equivalence and the remaining arithmetic

For every fixed q and every ε>0, the bound
```
max(  ||C restricted to 1⊥||, |M−Li(X)|  ) = O_{q,ε}(X^(1/2+ε))
```
is equivalent to Dirichlet GRH (including ζ) when required for all q. For q with no nonprincipal character, use norm zero. Under GRH this follows from the [usual conditional estimate for ψ(x,χ)](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/17.0_pp_419_451_Conditional_estimates.pdf#page=7), partial summation, and the prime-power error O(√X log²X). Conversely partial summation converts the displayed bound to the same square-root exponent for Σ_{n≤X}Λ(n)χ(n)−δ_χ X after replacing ε by a smaller value. Mellin integration gives −L′/L holomorphic on Re s>1/2 after subtracting the principal pole. The functional equation and primitivity reduction give the claimed confinement. Removing the finitely many primes dividing q from the principal count does not affect the criterion.

The missing estimate is precisely cancellation for the **actual registered sequence**. A sample from the uniform residue distribution, a norm bound on the physical rectangle, or inspection of unmarked tournament spectra cannot supply it. This note makes no conductor-uniform estimate.
