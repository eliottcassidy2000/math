# Exact Catalan chart loss at any fixed cycle rank

The [forest transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/bea2567389e54694adc50c5adcb4910f1ec457a1/abstract-concepts/catalan-actual-edge-loss-bridge-transfer.md) and [cycle port kernels](https://github.com/eliottcassidy2000/math/commit/93b69e44a992920a838b76f1202399383b4bb764) avoid carrying a residue at every shore vertex. The same can be done for **arbitrary cyclic shores**: each independent cycle contributes one closure register, except that in each nonbipartite component its first odd cycle consumes the root phase instead. The resulting min-plus computation is exact for the marked local loss table ℓ, not for unrestricted #600.

## Build the syndrome

Work modulo m=2k+1, with shore residues r_v, total W and edge labels y_uv=r_u+r_v. Fix a rooted spanning forest. For a vertex v let σ_v be (−1) to its tree depth. Along tree edges one can solve uniquely in terms of an unspecified root phase x:
```
r_v = σ_v x + q_v(y),    q_root=0,    q_child=y_parent,child−q_parent.
```
Here each q_v is a linear form in tree-edge labels. A chord uv has closure condition y_uv=q_u+q_v+(σ_u+σ_v)x.

* In a bipartite component all these coefficients of x vanish. Retain each closure equation and add the fixed mass part Σ_v q_v; the remaining mass can move by any multiple of χ=Σ_v σ_v.
* In a nonbipartite component choose one same-sign chord. Its coefficient ±2 is a unit since m is odd. Solve its equation for x and substitute into the remaining chord equations and the mass, using no separate root register.

If g is the gcd of m and the χ values of the bipartite components, the final mass register is modulo g (use g=m when there are no such components). The independent root phases can supply any missing multiple of g, and only those. With β the total cycle rank and o the number of nonbipartite components, there are β−o closure registers modulo m, plus that mass register. Across components the closures are separate but the mass register is shared. The target syndrome is zero for every closure and W mod g for mass.

## Price and complexity

Each edge e has a syndrome column a_e. Choose its label y∈Z_m, pay ℓ(y), and add y a_e to the running syndrome. Starting at zero, one min-plus pass over the edges yields the exact cost at the target, using at most m·g·m^(β−o) elementary updates per edge. Backtracking recovers the labels, then the root phases recover actual shore residues. Under the original central-chamber assumptions these give actual widths and the edge counts optimized by the local table.

With a subadditive common table, identical syndrome columns can be merged first: two labels on identical columns can be replaced by their sum on one actual edge without increasing cost. Equivalently shortest paths may reuse a generator; all uses of a particular edge combine to one actual label. This cancellation is legitimate only because the syndrome keeps all cycle closures and the shared mass, not just independent port values.

The construction recovers the forest algorithm at β=0; for one odd cycle it leaves no closure register in that component, reproducing the observation that all edge labels are independent even though the total mass is not. The new point is that cycles that intersect in arbitrary ways need no extra registers beyond their independent closures.
