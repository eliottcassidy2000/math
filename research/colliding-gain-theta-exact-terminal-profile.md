# The marked two-terminal profile is exactly what gluing can read

This extends the additive-digit coloring from [the original collision ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1b1e657d0797eb209a8e5299da2f4eaabefbc5ae/sources/colliding-projective-fibers-gain-colouring.md) and [the cactus cycle calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3f9ef79f49b20de00782402a967b06039f0b408c/sources/colliding-projective-cactus-gain-fibers-andcycle-construction.md). This is a finite local comparison statement, not an absolute-shtuka existence or uniform height theorem.

**The sufficient and necessary retained data.** Work over F_p, p odd. Fix two distinct marked terminals s,t and pin x_s=0. Every oriented edge u→v forbids x_v−x_u=g_e. Write F(d) for the number of assignments with x_t=d and N=Σ_d F(d). Two networks can be glued in parallel by identifying corresponding terminals (all other vertices disjoint). The new number of assignments after pinning s alone is Σ_d F(d)G(d). They can also be glued in series, identifying t of the first with s of the second. Translation of the second chart by the color of the glued vertex gives the convolution (F*G)(d)=Σ_u F(u)G(d−u). Thus a two-terminal series-parallel expression composes with no loss, and rebracketing within either operation is harmless.

The profile is not merely sufficient: it is the exact equivalence invariant for counts in all parallel contexts. A single fresh two-edge path with total gain h has profile p−2+1[d=h], since the two forbidden colors for its interior vertex coincide exactly when d=h. Its glued count is (p−2)N+F(h). Even if N is not initially known, summing these counts over h gives (p−1)^2 N. Every h is possible even with both edge gains nonzero: use a,h−a with a distinct from 0 and h. Therefore equality of all such tests is equivalent to equality of the whole profile. This distinguishes storing an end-to-end marked distribution from retaining every interior choice.

**Parallel paths and the 3→5 seam.** For a path of length L and total gain g, put ε=(−1)^L and B=((p−1)^L−ε)/p. The profile is B+ε·1[d=g]. Proof: subtract the gains, then count L nonzero increments of sum d−g. The count for L=1 is 1−1[d=g]; multiplying one more factor by convolution gives f_{L+1}(d)=(p−1)^L−f_L(d). For disjoint paths with common terminals, multiply the profiles pointwise:
[
F(d)=\prod_i\bigl(B_i+\epsilon_i,1[d=g_i]\bigr).
]
Outside the set of named path gains the answer is the constant ∏B_i. For a closed count, the partition by equal gains suffices. Opening the same network for future gluing requires the *names* of gains, but only at the exceptional coordinates; a query at h reads just F(h). Expanding gives the contribution of any subset J of coincident paths as ∏_(i∈J) ε_i ∏_(i∉J) B_i; for J empty multiply by p. In particular the three-path term is not the sum of the pair contributions. With lengths 1,2,3 the cycles have lengths 3,4,5 and share edges. The isolated triangle, square and pentagon law survives on each cycle, but they are no longer independent cactus blocks.

**Two literal charts.** Use p=11. The path lengths 1,2,3 have B=(1,9,91) and ε=(−1,+1,−1). Take edge gains respectively [1], [1,1], [1,1,1] in A and [1], [1,1], [1,1,2] in B. All three pair cycles in either chart are unbalanced, so *every individual cycle count agrees*. Both pinned totals are 8272, and both closed gain-equality partitions are discrete. At d=3, however, F_A(3)=810 and F_B(3)=819. Glue the fresh path [1,2]. The new pinned totals are respectively 75258 and 75267, differing by 9. The connector alone is the same and both closed inputs are indistinguishable by the listed counts.

These are realized in the actual second-digit colliding-unit sector, not just as abstract edge tables. At each vertex put a group of marks tied by comparisons through precision two. Assign each of the eight edges its own distinct low residue r_e from F_11^× excluding −1; for the endpoint marks of u→v use r_e and r_e+11r_e g_e modulo 121, respectively. Nonzero gains make each edge pair collide through exactly one digit. Distinct low residues give no accidental positive-depth cross collisions. At digit one the connected graph has a common multiplier digit fixed by the pivot; at digit two the normalized endpoint marks have the specified forbidden difference, with the convention source minus target for the mark-color difference (equivalently negate all colors to use the displayed edge convention). Swapping A for B preserves all individual collision depths, inside-group comparison precisions, and the connector. In general this private-residue realization works whenever the number of distinct edges is at most p−2 and each edge gain is nonzero.

**Replay.** This enumerates the actual digit-color assignments, rather than the closed formula.

```python
from itertools import product
def count(n, es):
    F = [0]*11
    for z in product(range(11), repeat=n-1):
        x = (0,)+z
        if all((x[v]-x[u]-a)%11 for u,v,a in es):
            F[x[1]] += 1
    return F
E = [(0,1,1),(0,2,1),(2,1,1),(0,3,1),(3,4,1)]
connector = [(0,5,1),(5,1,2)]
for a, wanted, glued in [(1,810,75258),(2,819,75267)]:
    es = E+[(4,1,a)]
    F = count(5,es)
    assert (sum(F),F[3],sum(count(6,es+connector))) == (8272,wanted,glued)
```

**Archive bridges.** The [toothpick fertility automaton](https://github.com/eliottcassidy2000/math/commit/df9ec446d9de49042dba459a6dadc1a766da066d) keeps the sites from which the next growth is allowed, not just population. Here those sites are the exceptional terminal differences. The [golden-quintic ray coordinate](https://github.com/eliottcassidy2000/math/commit/0f74da7c1c3b188d0d793764bb83225f0878c502) separates the affine multiplier from its translation phase; the closed cycle-balance test similarly quotients a translation that a marked connector can read. The [tetrahedral defect-pair descent](https://github.com/eliottcassidy2000/math/commit/25da9f2ce6016872945098ad178cf1392253c5f7) keeps a translated overlap instead of two marginal defect counts; Σ_d F(d)G(d) is the exact local overlap replacing those marginals. None of these analogies identifies the underlying carriers.
