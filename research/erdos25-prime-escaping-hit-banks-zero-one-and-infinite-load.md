# Prime-escaping hit banks replace finite reciprocal coordinate loads

[Hadamard's conditional second-moment test](https://github.com/eliottcassidy2000/math/blob/9e4f599ecad7cb81d93c7c596f094c054ec7ad2b/research/hadamard-erdos25-outside-finite-prime-load-conditional-second-moment.md) uses finite reciprocal hit load at each outside prime to make the infinitely-many-hit event a tail event. A different certificate works when every outside prime has infinite reciprocal load. It keeps the actual prime support of a bank rather than its raw read count.

Fix a shared Haar coordinate x, restrict to compatible outside rows D_i modulo b_i>1, and write P_i for their nonempty finite prime support. Outside coordinates have the product Haar distribution. For a finite prime set P let
```
E_P=union_(i: P_i∩P=empty) D_i,
E_esc=intersection_(P finite) E_P.
```
The event E_esc holds exactly when there is an infinite sequence of hit rows with mutually disjoint prime supports. Indeed recursively avoid the finite union of supports of all previously selected rows; the converse uses pairwise disjointness and finite P. Thus E_esc implies infinite ordinary hit multiplicity. It can be strictly stronger.

**Exact zero-one characterization and a useful sufficient condition.** E_esc is a tail event: deleting all rows using any fixed finite prime set P leaves it unchanged, since a fresh finite exclusion can always include P. This gives a representation using only coordinates outside P, so the Kolmogorov zero-one law applies. Moreover Pr(E_esc)=1 iff inf_(P finite) Pr(E_P)>0; use a countable increasing sequence of exclusions exhausting the outside primes and continuity of probability from above. In particular the criterion holds if for every finite P there is a finite bank F avoiding P with positive mean s_F and
```
sum_(i,j∈F, compatible) gcd(b_i,b_j)/(b_i b_j) ≤ K s_F²
```
for one finite K independent of P (it may depend on the fixed shared coordinate). Cauchy–Schwarz makes Pr(E_P)≥1/K. No finite reciprocal load or diverging mean in any one bank is required.

A direct equivalent certificate uses independent banks: recursively select F_j while avoiding every prime of the preceding banks. Their union-hit events are independent. A uniform positive hit probability suffices, or more generally any such sequence with divergent sum of lower hit bounds. Conversely if Pr(E_esc)=1, then Pr(E_P)=1 for each finite P. By continuity of the finite-bank union, one can find disjoint-support banks with success probabilities ≥1−2^(-j). This proves that independent-bank extraction is equivalent to the escaping event itself; no implication to ordinary hit multiplicity in the reverse direction is asserted.

The earlier finite-coordinate load plus divergent-bank second-moment condition implies this escaping criterion: deleting the finitely many coordinate classes removes at most a bounded first-moment bill, so a bank with mean tending to infinity loses a vanishing fraction of it. Its nonnegative second moment only decreases. But the new criterion also allows finite means or unbounded reciprocal load on every outside coordinate.

## A literal all-infinite-load family

Partition odd primes into disjoint sets R,S each with divergent reciprocal sum (alternate finite blocks of reciprocal mass at least one). On the even shared core take zero residues and **every** modulus 2rs for r∈R,s∈S. These are distinct squarefree moduli with three prime factors, no modulus dividing any other.

At each outside r the total conditional reciprocal load is (1/r)sum_(s∈S)1/s=∞, and the same holds at every s. Nonetheless for any finite exclusion P take finite R_0⊂R\P and S_0⊂S\P with reciprocal sums A,B≥1, and the entire rectangular bank of pairs R_0×S_0. Its outside hit count is Z_R Z_S, where Z_R and Z_S are independent sums of Bernoulli prime hits. Their means are A,B and each variance is at most its mean; hence
```
E[Z_R² Z_S²]/(E[Z_R Z_S])² ≤ (1+1/A)(1+1/B) ≤4.
```
This verifies the escaping criterion uniformly for every P despite the infinite load at every coordinate. In fact R_0 and S_0 can have arbitrarily large means, making the ratio tend to one. The shared core is a single cylinder. Outside divergence on it is now certified; all odd integers survive, and under the cited stopped shared-core theorem the harmonic delayed multiplicity satisfies V=W. This is a restricted arithmetic example, not a counterexample to or unrestricted proof of Erdős #25.

Archive operations: [marked Poisson outer overlaps](https://github.com/eliottcassidy2000/math/commit/6b54811a96467a7be587cb1b56db547688cecfe5) motivate extracting independent physical prime blocks; [Petersen hereditary pinning](https://github.com/eliottcassidy2000/math/commit/90c2b42593a2df71b16a733bfb624a697dc3d1d4) suggests a criterion robust to every finite deletion rather than one fixed global repair; [rooted Burnside fiber counts](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3) suggest retaining the distinct support/label structure rather than inferring a named realization from aggregate counts.
