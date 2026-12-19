# Colored wheel twists read the fixed points of any sheet permutation

Extend the [two-sheet colored cycle](gilbreath-wheel-pure-order-ties-by-twisted-colored-cycles.md) to c≥2 sheets and k≥3 colors. The ck named holes are (i,s), with cyclic layer i and sheet s. Between successive layers use identity matchings except at the seam, where the matching uses σ∈S_c. Use one collision prime p_i>ck for each color, and no other active primes through the chosen cutoff. As in the two-sheet case, at p_i identify each matched pair into one nonzero residue and give all remaining holes distinct nonzero residues. The mark is 0.

If U counts holes surviving the wheel, then
```
E_σ[z^U]−E_τ[z^U]
 = (Fix(σ)−Fix(τ)) z^((c−2)k) (z−1)^k / ∏_i(p_i−1).
```
Indeed any proper color subset forgets the twist by separately relabeling the sheets on each path. Selecting one edge of each color, the endpoint count is 2k minus the number of successive sheet matches. Summing weights for supersets of its endpoints gives a common factor z^((c−2)k)(z−1)^(2k) times the transfer trace with M=J+(t−1)I, t=z/(z−1) and J the all-ones matrix. The constant sheet line has the same multiplier for every seam; on its orthogonal complement M is scalar t−1 and the trace of the seam is Fix(σ)−1. This proves the formula by substitution.

In particular, at c>2 no single test in this family distinguishes seams with the same number of fixed sheets. But a sequence of named return tests using powers σ^r does recover the entire cycle type: Fix(σ^r)=Σ_(j|r) j a_j for a_j the number of j-cycles, so Möbius inversion recovers every a_j. For example, on four sheets a four-cycle and two disjoint transpositions give identical count laws on one return; their squared seams differ by four fixed sheets. This is an exact instance of the archive's distinction between the first trace and repeated transport before forgetting the names.

For c>2 these constructions have zero difference at z=0: they distinguish survivor counts but not fully guarded fractions. For c=2 the earlier pure-order formula is recovered, including its full-fence parity effect. This finite CRT construction says nothing about the frequency of any actual prime pattern.
