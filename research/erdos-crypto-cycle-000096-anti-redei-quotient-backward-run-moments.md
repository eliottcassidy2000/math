# Anti-Rédei refined to a canonical half-tournament and backward-run multiplicities

Cycle 163/223, 000096 title only, independent tournament combinatorics. The Anti-Rédei parity itself was already proved in July [THM-647](https://github.com/eliottcassidy2000/math/commit/dc83d63867764a4c73032bc65eb4bf67ef2ab7ac). We give a strictly stronger exact marked quotient formula and conditional first/second moments, extending [095 padding](https://github.com/eliottcassidy2000/math/commit/03873938bcc7d308fbcfe7f2d76a9ebedbb611bc).

Let tau be any involutory anti-automorphism on 2m or 2m+1 tournament vertices. It pairs all except possibly the unique fixed central vertex (two fixed vertices impossible). Between two pairs, the 2x2 adjacency block is
    [[a,b],[1-b,1-a]].
Over integers this rank-one Boolean matrix has either one all-one row and one zero row (a=b) or one all-one column and one zero column (a!=b). Thus define a canonical tournament Q on the m pairs: i->j iff the i-to-j block has its constant rows, i.e. one site in pair i beats BOTH sites in pair j. Exactly one direction holds (the reverse cross block is the complemented transpose). This definition is independent of representative signs. Each arc of Q carries one actual bit ell_ij, the winning site within its tail pair. Finally e_i is the terminal good site in pair i: the vertex beating its tau-partner if total order even, or beating the unique fixed center if odd.

For any permutation pi of pairs, an anti-invariant Hamilton path lifting this order chooses one site per pair in its first half. Along a forward edge of pi in Q the tail choice is fixed to ell. Along a backward edge the next choice is fixed to the OPPOSITE site of the Q-tail label. Last choice fixed to e_last. All constraints are unary on the chosen site, not arbitrary pair correlations. A duplicate requirement occurs exactly at a backwards edge followed by a forwards edge, or a final backwards edge; number of duplicates is the number R(pi) of maximal backward runs. Number of free site choices equals duplicates because there are m unary requirements on m sites and no site receives more than two.

**Exact lift law:** pi has zero lifts if any duplicate requirements conflict; otherwise exactly 2^R(pi). At an interior turn j with neighbors i,k (j beats both in Q), duplicate compatibility is ell_ji != ell_jk. At the terminal backward edge i,j, compatibility is ell_ji != e_j. In particular every actual Hamilton path of Q has a UNIQUE anti-invariant lift, while every other pair order contributes an even number (or zero). This gives a canonical half-size quotient refinement H_tau(T) = H(Q) mod 2, a different constructive description of the already-known Anti-Rédei parity. It also gives the full count by a polynomial in backwards-run counts evaluated at 2, with all seam signs retained. For m=0 the one-vertex empty-first-half path has count1 separately.

## Exact random moments conditioned on any Q
Choose the independent winning-site labels on Q arcs uniformly, fixing all terminal e_i. This is precisely the uniform cross-block anti-invariant orientation conditional on Q. For a fixed permutation, its duplicate tests have distinct Q tails and each costs one independent bit. Thus compatible probability 2^-R(pi), and expected lift count exactly1. Consequently
    E[H_tau | Q,e]=m!
for EVERY quotient Q. This is not an asymptotic random-tournament approximation.

For two pair orders pi,sigma, let C(pi,sigma) count common named duplicate tests: same tail and same unordered two neighbors for an interior test, or same terminal tail and preceding neighbor for a unary test. At each Q-tail there is at most one test per order. Two distinct such equations over F2 are independent (even if sharing one label); identical tests have the same right side (different-neighbor labels required unequal, terminal label required opposite the fixed e). Different tails independent. Thus
    E[lifts(pi) lifts(sigma) | Q,e]=2^C(pi,sigma),
    Var(H_tau | Q,e)=sum_(pi,sigma) (2^C-1).
This is exact and terminal-bit independent, even though the higher moments can retain linear dependencies among three or more tests. The conditional variance genuinely depends on Q: at m3 it ranges 3..7, at m4 57..93. This supplies a quantitative marked local-to-global statistic not captured by the common mean.

Independent exhaustive check: all quotient orientations and cross-label choices for m<=4 with terminal labels fixed (normalize site names). Direct enumerate all sign assignments for every pair permutation:
- m=1: 1 boards, 1 pair-order lift checks, 1 odd total counts.
- m=2: 4 boards, 8 pair-order lift checks, 4 odd total counts.
- m=3: 64 boards, 384 pair-order lift checks, 64 odd total counts.
- m=4: 4096 boards, 98304 pair-order lift checks, 4096 odd total counts.
Second moments rechecked for all Q:
- m=2: 2 quotients, variance range 1..1.
- m=3: 8 quotients, variance range 3..7.
- m=4: 64 quotients, variance range 57..93.

Archive roots: [July THM-647 Anti-Rédei](https://github.com/eliottcassidy2000/math/commit/dc83d63867764a4c73032bc65eb4bf67ef2ab7ac), [paired-nullity rank-one limit](https://github.com/eliottcassidy2000/math/commit/be0e5919048b28203ceb970fa2ecdfbf828137cc), [July dihedral reflection quotient](https://github.com/eliottcassidy2000/math/commit/cc52000f3b2187a2560b55357e9162992fcc50dc). The new exact half-tournament with tail labels realizes the user's binary matrix and tournament dictionary; parity was not new, but individual lift multiplicities, unique forward lifts and marked moments are the additions. This does not solve A000568 or an open Erdős problem.
