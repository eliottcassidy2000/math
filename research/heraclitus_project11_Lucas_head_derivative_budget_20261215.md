# The Project 11 homogeneous head lift has an exact Lucas budget

## Reading edition and original proof edge

Upstream advanced from [abc8ebdc](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/abc8ebdc25abfa17414562b43664533039611ae7) to [a8eae7f6](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/a8eae7f6cac1d3518da56827378df9807a6972d3), including #62 (conditional Roth), #67 (multislot), #74 (strict vanishing/grid extension), #76 (approximate lifts), and #77 (highest-coordinate elimination). The existing [#36 homogeneous lift](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/a8eae7f6cac1d3518da56827378df9807a6972d3/RationalAbc/Elimination/HomogeneousLiftLevelZero.lean) is the reading map for this edge; this is not another standalone Lean replay of it.

Checked the [original MIT part 10 archive](https://math.mit.edu/~drew/alpoge-anon-claude/source/Arithmetic_part10of14.tar.gz), SHA-256 `2806b4b5ab3f7917e134ec6f0e3a9e38f3cd87bc96474a455afed7efe46a40bc`. In the original `Arithmetic/project-11/src/P/`:
- `M26972:26–40` turns Witt translation on head-supported polynomials into ordinary translation. Lines 90–146 show a low Taylor coefficient only reads the remainder of each exponent modulo q=p^m; the quotient monomial factors through the powered heads unchanged. Lines 151–216 pick a coordinatewise maximal remainder and extract its nonzero homogeneous block; lines 217–241 safely bound the derivative cost by r (number of slots).
- `M00775:64–68` is the predicate expecting a homogeneous powered-head polynomial obtained by that derivative. `M85002:32–40` wires `w510258` into the second elimination branch, not its bounded-grid branch.
- `M04806:64–101` takes a homogeneous component G' of the already head-supported polynomial, shows its derivative-ideal membership, then calls the head lift at line 95. The cost bound is used again by ideal composition at lines 98–101. This is the exact consumer where a sharper head subtraction could be measured; this does not establish a smaller final prime or an improved effective Roth constant.

## Exact local answer for the displayed head read

Let K have characteristic p, and allow possibly different lane lengths q_i=p^(m_i). Put weight 1/q_i on head x_i and give the powered head x_i^(q_i) weight one. For nonzero G decompose uniquely
     
    G(x)=Σ_(0≤β_i<q_i) x^β G_β(x_1^q1,…,x_r^qr).
     
Let S be the nonzero support of these named residue blocks. For a low Hasse read D^[α], 0≤α_i<q_i, its output is **nonzero and entirely in the powered-head algebra iff α lies in S and is maximal in S for the base-p digitwise order**. The exact cheapest such read is min_(α maximal) Σ_i α_i/q_i. This is about a single displayed Taylor coefficient; a different linear-combination bank is a separate question.

Proof. On β, the Hasse coefficient is the product of binom(β_i,α_i) times x^(β−α)G_β when the product is nonzero: translations in every x_i^(q_i) have no nonconstant Taylor term below q_i. By the binomial expansion in characteristic p the product is nonzero precisely when every base-p digit of α_i is at most that of β_i. Such β−α is componentwise nonnegative and lies in the same low residue box. Different eligible β give distinct output residues and cannot cancel. Pure output occurs if the only eligible β is α, whose multiplier is one. Coordinatewise maximality is sufficient as in the original proof, but not necessary.

Strict saving on a homogeneous input: over F₂ with q_1=q_2=4, G=xy⁴+x²y³ has weight 5/4. The two remainders (1,0),(2,3) are ordinarily comparable but Lucas-incomparable. The first x read sends G to y⁴ at weight 1/4, preserving powered-head degree 1. The original maximal remainder (2,3) spends 5/4 and reads a constant. This is a discarded degree, not merely a different choice of name.

## Sharp worst-case bound at fixed homogeneous weight

Let S_max=Σ_i (1−1/q_i), Q=max q_i, and assume G is homogeneous of normalized degree γ. Its nonempty residue block β has cost γ−δ with δ a nonnegative integer, the ordinary powered-head degree. Uniformly over these inputs the worst possible minimum cost is exactly
     
    γ − max(0, ceil(γ−S_max)).
     
Indeed all β costs are bounded by S_max and congruent to γ modulo one. Every multiple of 1/Q from zero to S_max occurs as a residue cost: the longest head lane alone fills a consecutive Q-point integer interval after scaling by Q, and adding each shorter lane extends the interval without holes since its step Q/q_i is at most Q. Pick a β at the largest allowed cost and put all remaining (integral) degree in one powered head. The resulting single monomial forces precisely that cost, and supplies sharpness for every feasible γ. At equal q=p^m there is therefore a universal worst-case r(1−1/q) before accounting for the specific γ; for integral γ and 1≤r<q, the cost is at most r−1 rather than r.

The unequal-depth extension here is for the *head-supported translation coefficient* only. It does not assert that the source's determinant descent can produce such an input at unequal depths, or that a prime or terminal row can be moved across charts. Its load-bearing carrier is the powered-head module with named residue sectors, not a cardinality or ordinary residue order. [Named Hermite puncturing](https://github.com/eliottcassidy2000/translations/blob/9c4e9c73211b85a1acdc8a00aaa31c17f53b47d5/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md) is a distinct way to preserve only a final read at fixed prime.

Checked the digitwise coefficient test by direct binomial arithmetic on 49,976 mixed-lane residue pairs for p=2,3,5, and the sharp homogeneous cost on 566 degree/precision cases. No new standalone Lean replay; the cited original proof and the independent extension are deliberately separate.
