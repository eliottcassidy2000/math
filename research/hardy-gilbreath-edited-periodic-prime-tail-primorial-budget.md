# Sporadic edits of a periodic prime tail still cost a primorial

This extends [the exact-period prime-wheel obstruction](https://github.com/eliottcassidy2000/math/blob/6da78c893545a9c228456d6e909552f3c700d4f9/research/gilbreath-prime-wheel-periodic-tail-primorial-width-tradeoff.md). Let q₀<…<q_(L−1) be primes, not necessarily consecutive. Let G be a fixed length-r positive integer gap template with pitch P (sum of its r entries). Assume that at most E of the L−1 actual gaps differ from the corresponding entry of the repeated template, and write B=floor(L/r), H=q_(L−1)−q₀. Assume 0≤E≤B−2. Put m=ceil(B/(E+1)) and assume all entries exceed m.

**Exact finite obstruction.** Every prime at most m divides P. Moreover
```text
H ≥ (B−1−E) P ≥ (B−1−E) · primorial(m).
```
For a given P there is a second form: if ℓ is the least prime not dividing P and all entries exceed ℓ, then at least ceil(B/(ℓ−1))−1 original gap edits are required.

## Proof

Read the B block starts (indices 0,r,2r,…). At most E of the B−1 steps between them can have pitch different from P: the intervening sets of r source gaps are disjoint. Remove the wrong-pitch steps. Among at most E+1 remaining components there is one with at least m vertices. This gives an actual arithmetic progression of m prime starts, all exceeding m. If p≤m and p does not divide P, its first p terms run through all residues modulo p and one is a composite multiple of p. Also the sum of all steps includes at least B−1−E copies of P, giving the span bound. The same argument with the first missing prime ℓ caps every unchanged component at ℓ−1 vertices, proving the edit lower bound. In the one-prime residue model alone this latter bound on the number of wrong-pitch steps is tight: take each component of length at most ℓ−1 through successive nonzero residues with increment P, and restart each component at the first residue using a positive step in the correct residue class. Actual prime realizations and all named lanes can add constraints.

For example, B=41 with at most three edits gives m=11, hence 2·3·5·7·11 divides the pitch and H≥37·2310=85,470. More generally, for a family of span H≤L^C with C>0 fixed, the prime number theorem applied to the boxed primorial forces m≤(C+o(1)) log L (bounded m is harmless). Since B≥L/r−1 and m≥B/(E+1), one obtains, even allowing the period and edit budget to grow,
```text
r (E+1) ≥ (1/C−o(1)) · L/log L.
```
In the case E≥B−1 this asymptotic conclusion already follows from r(E+1)≥rB, so no wheel argument is needed. The bound tests disagreement with one fixed template; it does not constrain arbitrary low-height aperiodic tails. In particular it is not a Gilbreath proof or a gap bound for the true consecutive sequence.
