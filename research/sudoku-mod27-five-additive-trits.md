# Five additive trits are necessary and sufficient for the mod-nine Sudoku shadow

This extends [Euler's sharp corruption and mod-27 repair](https://github.com/eliottcassidy2000/math/blob/783c2eab3a1420576180e9d1e44b9065a1b98f66/research/sudoku-polynomial-shadow-minimum-band-corruption.md). The input is a 9×9 board on symbols 0 through 8, already known to have legal rows and boxes and the same additive polynomial column reports modulo 9 as a valid board. An additional **additive mod-27 report** has the form

    Q(B) = sum_c sum_r f_c(B[r,c]) mod 27,

where the integer polynomial may depend on the column but not the row. The reported residue is arbitrary, not just a pass/fail bit. Coefficients and queries may be selected adaptively. This is a test of the moment-shadow model, not a time bound for the Sudoku search algorithm.

**Theorem.** Exactly five such reports are necessary and sufficient in the worst case to decide validity. With one erased report of known position, six fixed reports are necessary and sufficient. Nine are necessary and sufficient if each report instead tests just one column-residue slot.

## Stack conservation gives nine binary coordinates

Write a symbol as a+3b with 0≤a,b<3. The mod-9 premise forces each column, for each a, to have three high digits whose sum vanishes mod 3. They are therefore either all distinct or all equal. Within a stack, all three boxes are valid, so the combined high-digit multiplicities over its three columns are (3,3,3) at each a. A defective column contributes a permutation of (2,−1,−1) to the deviation from the distinct distribution. One or two such vectors cannot sum to zero; three sum to zero exactly when the repeated high digits are different. Thus **each stack and residue has one binary defect mark**, even though its three columns can carry different repeated values.

For the selected leftmost column c of a stack and residue a, put

    E_a(x)=1−(x−a)^18,
    R_(c,a) = sum_r E_a(B[r,c])(B[r,c]−a)^2 mod 27.

The indicator E_a is 1 or 0 modulo 27 because every unit has order dividing 18. The report R is 18 for a loyal slot and 0 for a defect. Therefore R−18 equals 9 times its 0/1 defect mark modulo 27. Group the nine marks into four pairs and a singleton. A pair sum is 0, 1 or 2, so mod 3 detects whether the pair is empty. Compute each group with one actual additive mod-27 report by adding its polynomials, and subtract the known valid baseline. For one erasure, take a sixth report that is the sum of the first five; the missing reported residue is recovered. With targeted slot reads one leftmost read per stack and residue is enough.

## Independent defects and the adaptive lower bound

Use indices r=3i+j and c=3k+l, with all letters in {0,1,2}. A valid starting board is

    B[r,c] = (j+k mod 3) + 3(i+l mod 3).

Independently at any of the nine pairs (k,a), replace the high digit i+l by l in the three rows j=a−k mod 3 of stack k. Every modified portion of each row is only a permutation among three cells in its own box, so rows and boxes stay legal. In that stack-residue exactly the three desired columns now carry triples. The supports of these operations are pairwise disjoint. All 512 defect subsets therefore occur on actual whole boards. A single defect uses six changed cells.

Subtract the value of any report on the starting board. Every individual defect has change divisible by 9, and disjoint support makes changes additive. Thus along the adaptive transcript on the starting board, the chosen t reports define nine vectors v_i in F_3^t. A nonempty subset summing to zero would follow exactly that same transcript and be incorrectly accepted.

The group algebra F_3[F_3^t] is F_3[y_1,...,y_t]/(y_1^3,...,y_t^3), taking y_j = X^(e_j)−1 for the standard generators e_j. The product of m factors (1−X^(v_i)) is zero for m>2t, since each factor has zero constant term and the maximum total degree is 2t. Its identity coefficient would be 1 if no nonempty subset summed to zero. Hence m≤2t is necessary. For nine marks at least five reports are needed, even with feedback. Erasing a predetermined report from a hypothetical five-report scheme leaves at most four on the valid transcript. A targeted-slot scheme must touch all nine independent coordinates on that transcript. This is the elementary group-algebra argument for the relevant case of the [Davenport constant](https://archive.numdam.org/item/JTNB_2011__23_3_715_0/).

## Transfer and scope

- **Schläfli reference pages.** [Named reference components](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) determine which ordinary links reuse the same actual edges. Here the physical stack plays the equivalent bookkeeping role: independence is proved on disjoint cell supports, not inferred from disjoint output names.
- **Gilbreath mixed Pascal seam.** The [same-start seam test](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) retains a named surviving wheel address across different local masks. The corresponding Sudoku operation is to keep the stack name until the conservation argument has reduced three possibilities to one mark. Pooling before taking that quotient can erase the entire triple.
- **Collatz first hits.** The [endpoint-budget law](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) retains surplus on a strict first-hit boundary. A zero-sum lower bound would transfer only after constructing independent physical orbit witnesses with the same cutoff and additive defect changes. Sudoku constructs that independence explicitly; arbitrary Collatz prefixes do not provide it.

The theorem detects any defect and does not recover its location. Recovering the full nine-bit pattern by F_3-linear reports would require nine reports: any nonzero kernel vector over F_3 is the difference of two distinct 0/1 vectors. There is no implication for a nonlinear or exact-integer report (one nonmodular count of decoded defect marks suffices). A direct check of the 512 constructed masks gives 512 legal row/box boards, a unique five-pool zero transcript, and minimum edit distance six from the starting board among defective masks.
