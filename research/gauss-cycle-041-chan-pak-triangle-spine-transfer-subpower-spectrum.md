# Chan–Pak triangle-spine transfer, extremal insertion order, and subpower spectrum

Cycle 56/223, 000041 (source protocol excluded; manifest title only). Return directly to the [Chan–Pak Hamiltonian-path value conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

Let F_T(q) count ordered q-slot path covers (empty slots allowed). Let S add one source to T (sink gives same count); let C replace a vertex of a directed triangle by the whole T, leaving other sites B,C singletons. Set F_T(0)=0 for nonempty T. The exact operators are
S F(q)=q F(q),
C F(q)=q²F(q)+q[F(q+1)−F(q−1)].
Indeed if the two new singleton vertices occupy distinct slots, there are q(q−1) placements, with one possibly empty T-path in each slot next to the singleton. If they share a slot, q choices: the special slot contains BC with no T-path, ABC/BCA/CAB with one nonempty T-path, or ABCA with two nonempty T-paths. Inclusion-exclusion over whether the special T-slots are empty gives F(q−1)+3(F(q)−F(q−1))+(F(q+1)−2F(q)+F(q−1))=F(q+1)+F(q)−F(q−1). Add the two cases.

For c_j = unordered nonempty j-path-cover counts, expand F=Σ c_j (q)_j. Then
S: c'_j=c_(j−1)+j c_j,
C: c'_j=c_(j−2)+(2j−1)c_(j−1)+j(j+2)c_j+j(j+1)c_(j+1).
Combinatorially for the same-slot case j choices, with 0,1,2 special T segments, versus j(j−1) choices and 0,1,2 segments in separate slots. This also gives the Hamiltonian recurrence H(C(T))=H(T)+F_T(2).

## Extremal order of a fixed inventory
The coefficient polynomials of F are nonnegative by the odd-cycle expansion of Grinberg–Stanley as used in the archived [coefficient lattice](https://github.com/eliottcassidy2000/math/commit/f2285f4cf8e22e76143bbba6d3c2b768a0bb5a82); the initial singleton F=q has this property and both operators preserve it directly by the binomial theorem. With composition notation
(CS−SC)F(q)=q[F(q+1)+F(q−1)]
also has nonnegative coefficients for a nonnegative coefficient polynomial, since odd powers cancel. Subsequent S,C preserve coefficientwise comparison (centered difference of a nonnegative monomial has nonnegative coefficients). Thus moving a source BEFORE a triangle can only increase every coefficient and the Hamiltonian value. For a fixed number of steps of each kind, all sources first gives the maximum and all triangles first gives the minimum. This is an exact structural insertion-order law rather than searching over all words.

For a transitive T_n, F=q^n, so H(C(T_n))=1+2^n. For a cyclic triangle with two transitive shores of sizes a,b and one singleton, allowed cyclic run words yield H=3+(2^a−2)+(2^b−2)+(2^a−2)(2^b−2)=2+(2^a−1)(2^b−1). This is a literal two-factor family, but does not by itself cover all odd targets.

## No density from the one-active-module spine, even after arbitrary multiplication
Consider arbitrary words from a singleton using S,C (either source or sink), then arbitrary transitive concatenations of resulting tournaments. The set of their H values ≤X is X^{o(1)}, hence cannot prove Chan–Pak by itself.

For a single word discard trailing sources (don't change H), and group its t triangle steps with s_i nonnegative sources immediately preceding step i. Put s=Σs_i. Just before these sources, the size n≥2i−1. Each Hamiltonian path gives n−1 different ordered two-path covers by cutting at one internal edge; distinct cuts/path pairs are distinct. Thus F(2)≥2H+(n−1)H=(n+1)H. After s_i sources the H is unchanged and F(2) multiplied by 2^s_i. The ensuing triangle therefore increases H by a factor ≥2^s_i·2i. On multiplying these estimates,
                             H≥2^(s+t) t!.
For H≤X, s≤log₂ X and t=O(log X/log log X). The number of possible nonnegative source-count lists is at most Σ_(t up to O(L/log L)) binom(floor L+t,t), L=log₂ X. Its log is O(L log log L/log L)=o(L), so the distinct single-spine values have the same subpower upper bound. Values are unaffected by the choice source or sink because the palette polynomials agree.

Let A be the set of distinct spine values >1. For every δ>0, Σ_(a∈A) a^(−δ)<∞, by the subpower bound (use exponent δ/2 in partial summation). Consequently Π_(a∈A)(1−a^(−δ))^(−1)<∞. This Dirichlet product bounds multiplicative multisets, and hence the number of their distinct products ≤X is at most const_δ X^δ. Transitive concatenation multiplies H exactly, since any Hamiltonian path traverses its strong blocks in order. The complete multiplicative closure remains X^{o(1)}. A proof of broad spectrum must introduce genuinely branching non-spine insertions or a different carrier, not just add more such words.

## Archive roots
- [Tournament path-cover coefficient lattice and all palette congruences](https://github.com/eliottcassidy2000/math/commit/f2285f4cf8e22e76143bbba6d3c2b768a0bb5a82).
- [Directed path-cover basis for vacancy phases](https://github.com/eliottcassidy2000/math/commit/6fc30ed980a70c6d6f9c403b1f097c3db14cdf58).
- [Complete middle-block observable](https://github.com/eliottcassidy2000/math/commit/2b9c1b4e16a4b4b958db4e820bae4f815fcad061).
Restricted construction barrier with positive order law; the full Chan–Pak conjecture remains open.