# Largest graph-cut restriction of every prime-field Pascal guard

Evolve [Euler's exact graphic/non-graphic boundary](https://github.com/eliottcassidy2000/abstract-structures/commit/39fee3f83b2bb46ca41fa67ea846716431f1bb5f) and the [binary Pascal graph decoder](https://github.com/eliottcassidy2000/math/commit/bc982583094ec57928c6a7fb33432d299bcf82a7). Even when the full odd-base code is not a graph cut space, one can find the **minimum number of reads to omit to leave an actual graph cut code** by one radix descent. The construction permits nonzero coordinate rescalings and edge orientations, as in Euler's result. It classifies *restrictions* (puncturing coordinates, no constraints on the removed values), not arbitrary linear compressions or integer lifts.

Let C(P,H) be the length P=p^m rank-H Pascal prefix evaluation code over F_p, with the radix monomial basis used by Euler. Count a selected coordinate as a coloop if its generator column does not belong to any circuit of the selected matroid. For weights a>0 and b≥0 define F(P,H;a,b) as the maximum of a times the number selected plus b times the number of coloops, under the graphic restriction requirement. The required maximum cardinality is F(P,H;1,0) and the minimum deletion count is P minus this number. The extra coloop weight is an exact gluing state, not an additional condition on which coordinates may be chosen.

## Radix recursion

Base: F(1,1;a,b)=a+b. For P>1 put M=P/p, t=floor((H−1)/M), J=H−tM. If t=0,
```
F(P,H;a,b) = F(M,J;p a, max(0,a+b−p a)).
```
If 1≤t≤p−1, set
```
x = a−t b
r = a+b                             if t=p−1,
    max(a+b, 2a−t b)                 otherwise.
F(P,H;a,b) = M t(a+b) + (Jr if x≤0, otherwise F(M,J;x,r−x)).
```
In particular each recursion descends one level with no branching; it either reaches the one-column code or stops at an independent basis. Record the optimal choices in each block in reverse to obtain an explicit graph and a retained coordinate bank. The cost to output the bank is at least its size; the rank and deletion count itself needs only O(m) arithmetic steps.

## Why the only extra state is the coloop

In block i, keeping k_i last-digit values produces Vandermonde columns with t private lower slots and shared highest slot v_i from C(M,J). For k_i≤t, the private projection has full column rank and these columns split off as independent coloops. For k_i≥t+1, call i active. Contract any t local evaluations in each active block and retain one more; interpolation recovers exactly the restricted base columns on the active set S. Thus a graphic lift must have graphic base restriction.

If a block is active and v_i is not a coloop in S, then k_i≥t+2 is forbidden whenever t≥1. Choose a circuit through v_i, reduce the other blocks to their base columns, and contract the circuit except v_i and one other column. That column supplies the infinity point. Any chosen t+2 finite evaluations in block i plus infinity form U_(t+1,t+3), which has U_(2,4) as a minor. Hence a noncoloop must use exactly t+1 readings. When v_i is a coloop, the active block splits off from the others and is U_(t+1,k_i); it is permitted for k_i=t+1 or t+2 (the latter only if within p) and forbidden beyond that, by the same minor. The case k_i=t+2 is a cycle: its unique relation has full support and rescaling realizes a signed cycle relation.

Conversely, if the active base is graphic, these constraints suffice. For each thin active block, k_i=t+1, interpolation expresses its base-edge symbol as a linear combination of the t+1 values with all coefficients nonzero, and every compatible tuple occurs; replace the edge by a path of length t+1 using those rescaled values. Thus those coordinates are all coloops if and only if their base edge was a coloop. Fat active blocks are separate cycles and have no coloops. Inactive coordinates are independent bridges. When t=0, an active block just repeats the base edge in parallel: use one copy to keep a base coloop or at least two copies to lose that status. This proves both the graph realization and necessity (in fact every disallowed restriction contains U_(2,4)).

For t≥1, start by filling every inactive block with t independent reads, earning t(a+b) per block. An active noncoloop improves this by x. An active coloop has gain a+b if kept thin, or 2a−tb if made fat. The latter alternative is absent if t=p−1. This gives base objective x |S|+(r−x)c(S). If x≤0 then it is at most rJ, since r>0, c(S)≤J and the noncoloop term is nonpositive; a base of rank J attains it. For t=0 the gains are p a on a noncoloop and max(p a,a+b) on a coloop, giving the other update. These optimizations also explain why inspecting the number of deleted coordinates in one block by itself does not solve the global problem.

## Exact examples and independent finite check

Over F3 at period 9, the optimal sizes at H=1 through 9 are
`9,9,9,6,7,9,9,9,9`.
Thus the two nearby nongraphic cutoffs 4 and 5 cost **three** and **two** omitted reads, not one each. At H=4 making one block a triangle while leaving the other two inactive retains only five; making all three active thin retains the optimum six. At H=5 one can take two active independent base columns, make both blocks triangles, and retain one read in the third. Over F5 at period 5 the full list is `5,3,4,5,5`, and over F7 at period 7 it is `7,3,4,5,6,7,7`.

For an independent finite upper check, form the raw F_p digit-evaluation columns. For each retained subset choose a greedy basis. For every nonbasis column, compute its fundamental support by basis exchange, form the corresponding binary unit/support matrix, and compare its ranks on every further subset with the original F_p ranks. A binary representation with the same chosen basis has no freedom in these supports. Therefore a mismatch excludes a graph; passing is used only as an upper bound, with the graph construction above providing the matching lower bound. This exact exhaustive check matches all three displayed lists.


## Sharp worst-case density across cutoffs

For fixed p let d_m=min_H F(p^m,H;1,0)/p^m and let ℓ=1/(p−1). Then d_m≥ℓ and d_m−ℓ=O(p^(−floor(m/2))) as m→∞. In particular the worst cutoff can force omitting asymptotically the fraction (p−2)/(p−1), and the lower retained fraction 1/(p−1) always works.

For the lower bound induct on m. If t=0 the fraction is inherited; if t≥2 keep at least tM reads; if t=1 the numerator is M+F(M,J;1,1), hence at least M(1+ℓ). For the upper bound, at m≥2 choose a top digit t=1 and choose J≤M/p realizing the worst cutoff on length M/p. At the next radix step, the zero digit sends weights (1,1) to (p,0), since p≥2. Hence d_m≤(1+d_(m−2))/p and subtracting ℓ gives the stated convergence. The proof supplies an explicit repeated digit choice for the near-worst window.


## Every graphic bank at once: weighted three-state enumerator

The block classification also gives a partition function, not only the optimum. Give each original coordinate i three scalar weights d_i,n_i,c_i for deleted, retained noncoloop, and retained coloop, respectively. The weight of a restriction is the product of its state weights. One radix pass computes the sum of those weights over all graphic restrictions in any commutative semiring. This permits unequal deletion penalties, forced reads, and the number of optimal repairs, not just symmetric read costs.

In a block, let E_k(w) be the coefficient of z^k in ∏_i(d_i+w_i z), with out-of-range coefficients zero. For t≥1 the weights of the new base states are:
```
D = Σ_(0≤k≤t) E_k(c)
N = E_(t+1)(n)
C = E_(t+1)(c) + E_(t+2)(n).
``
For t=0 the same update becomes D=E_0(n), N=Σ_(k≥1)E_k(n), C=E_1(c)+Σ_(k≥2)E_k(n), since parallel repeats remove the coloop exactly when at least two are kept. At P=1 the result is d+c. The state formulas enumerate disjoint choices because the active base bank is determined uniquely by the retained original coordinates, and the listed configurations are exactly the independent, series, and isolated-cycle cases. Use (1,X,XY) for the ordinary size/coloop polynomial. Use the max-plus semiring for optimization, set forbidden states to minus infinity to enforce requirements, and pair the score with its multiplicity to count optima (ties add, products multiply counts). The finite symmetric recurrence above is the uniform max-plus specialization. In particular, nonuniform choices of which coordinates to keep do not require treating a whole block as an undifferentiated weight.

## Three archive connections

- [Integral Smith seams across cyclotomic cuts](https://github.com/eliottcassidy2000/math/commit/a5938e5cdccf29046cfbf35dd9fb99d290472cb7): isolate an overlap type before choosing bases. Here the overlap flag is whether an active column is a coloop; it controls whether extra local reads can close independently.
- [The square-sum curvature switch](https://github.com/eliottcassidy2000/math/commit/6547d00c7a9654e7217e4dd100c641394a390eb0): a local change that preserves some contacts need not preserve the system across a join. Here the extra read is lawful on an isolated active edge but creates a four-point minor when the edge is coupled to a circuit.
- [Fibonacci Frey split clocks and Ferrers ambiguity](https://github.com/eliottcassidy2000/math/commit/fc31296a47a20996242893a3025868349d79e29d): a coarse clock can omit a local state that matters on extension. The weighted coloop count is precisely the extra state that makes the present radix optimization close; no identification with the Frey model is asserted.
