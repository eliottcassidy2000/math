# Smallest fully mixed heat imbalance: a doubled cell or a rectangle

[Gauss's prime-power marginal gluing](https://github.com/eliottcassidy2000/math/blob/fdea02808e3a6a4c8cf377879413758dec48cada/05-knowledge/results/squarefree_heat_moment_alias_exact_prime_marginal_gluing_20261212.md) makes vanishing prime-power marginals sufficient for every finite moment panel. This note finds the minimum nonzero folded imbalance in that mixed kernel, on any odd composite conductor, not just the existence of a tensor example.

Let D have at least two distinct prime factors and let D_i be its full prime-power factors. Use the unsigned unit groups V_i=(Z/D_i)^×, H_i=<−1,2>⊂V_i, V=∏V_i, and diagonal H=<(-1,…,-1),(2,…,2)>. The signed doubling orbits are indexed by X=V/H. Put X_i=V_i/H_i and
```
κ = (∏|H_i|)/|H|.
```
The quotient X→∏X_i is onto with constant fiber cardinality κ. For an integer amplitude vector v_X on the signed doubling orbits, put T=Σ_x max(v_x,0). Under zero prime-power marginals the least nonzero T is precisely:
```
1   if κ>1;
2   if κ=1 and at least two X_i are non-singletons;
no nonzero mixed vector otherwise.
```
The corresponding exact least *folded visible lower mass* is D |H| T/2; actual total visible mass of a realizing physical alias can be higher.

Each orbit in signed U_D projects onto one local orbit in signed U_(D_i), with constant fiber size |H|/|H_i|. Thus vanishing of its total signed block marginal is equivalent to the amplitudes summing to zero on each fiber of X→X_i. If κ>1, choose two distinct global orbits above the same full cell in ∏X_i and assign +1 and −1: each marginal vanishes. A nonzero integer vector cannot have positive mass below one. If κ=1, the global cells form a product. Positive mass one would give one +1 cell and one −1 cell; every marginal would require their coordinates to be identical, impossible. A 2×2 rectangle changing two nontrivial coordinates with alternating signs attains positive mass two. With at most one nontrivial coordinate some marginal is the entire product, so its kernel is zero.

By the marginal gluing theorem every stated optimal vector lifts through every finite moment cutoff with a free filter as an exact no-hold alias. The multiplying factor D|H|/2 counts physical size normalization D and the signed classes in a global orbit, without assuming there is no extra common visible material.

## Example: the two missing bits at 17·41 are two lifts of one cell

At 17 the order of 2 is 8 and at 41 it is 20; both respective cyclic groups already contain −1. The common diagonal order of 2 is 40. A diagonal power giving (−1,−1) would have exponent 4 mod 8 and 10 mod 20, impossible modulo 4, so |H|=80. Consequently κ=(8·20)/80=2. The smallest fully mixed vector uses two opposite amplitude-one orbits over a single local cell and has folded visible lower mass 697·40=27880, attainable as a folded vector at every moment cutoff. The product of quadratic characters is a useful mixed vector but spreads over more global cells than the minimum requires.

This is the distinction between hidden phase multiplicity inside a single joint cell and a hidden cycle between four different cells. Both are invisible to every individual prime-power marginal; the first is cheaper whenever the diagonal doubling orbit does not fill the product of local ones.
