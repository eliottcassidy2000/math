# Bounded signed Pfaffian witnesses: three chords at order six, five at seven

Following the [one-chord order-five result](https://github.com/eliottcassidy2000/each-problem/commit/e184ca509035fafe2d1dde03552edcd37bf37204), the exact minimum numbers of positional chord reads are three at order six and five at order seven. Both can be attained with Hamilton weights in [−1,1]. The lower bounds even allow unrestricted real weights and dependence on the labeled order as well as the selected chord orientations. These are finite results, not a proof of the all-order Pfaffian inequality.

For a path order π, a read (a,b) with a<b returns 1 iff π_a→π_b. Pack the bits in listed order starting at the least significant bit. Multiply the following weight by sgn(π), then sum over all Hamilton orders.

* n=6: read (0,3),(1,4),(2,5). Weight table in mask order is
  `[-1,0,1,0,0,3,0,3]/3`.
* n=7: read (0,3), (0,5), (1,5), (2,5), (3,6). Weight table is
  `[-5,0,0,5,-5,0,0,5,-5,0,0,4,-5,0,0,4,0,-2,0,3,0,0,0,5,0,3,0,7,0,5,0,9]/9`.

## Exact verification and lower bounds

Use the skew sign matrix with a last all-ones border column when n is odd. For a fixed positional bank, sign-average any proposed labeled-order weighting under relabelings, as in the [radius-two obstruction](https://github.com/eliottcassidy2000/math/commit/88429b049b322d68fda0c70063aaf23811b95a0c). This keeps the observed bits unchanged and replaces the weight by sgn(π)f(bits) for a single real table f. Hence it suffices, and is necessary, to solve one integer linear system per bank. For each tournament its coefficient in column b is the sum of signs of the Hamilton paths reporting b; the target is its (bordered) Pfaffian. Under any relabeling both the whole row and target multiply by the sign of that relabeling, so orbit representatives suffice.

The replay canonically marked the orbit of each first unmarked lexicographic tournament mask by all vertex relabelings. This gave 56 representatives at n=6 and 456 at n=7. For each orbit representative, enumerated permutations for the Hamilton-row terms and used the recursive Pfaffian expansion along its least remaining label for the target. Multiplying through by the denominators above gave zero integer residual on every representative.

Checked all 56 banks of size ≤2 at n=6 and all 1,941 banks of size ≤4 at n=7, including the empty bank. Their augmented integer systems were all inconsistent over the rationals, hence over the reals. One can replay the lower bound with the following fraction-free loop, with integer row including the target in its last slot:

    pivots = {}
    for row in representative_rows:
        for j in range(number_of_columns_without_target):
            if row[j] == 0: continue
            if j not in pivots:
                pivots[j] = row
                break
            a = pivots[j]
            g = gcd(abs(row[j]), abs(a[j]))
            row = (a[j]/g)*row - (row[j]/g)*a
            divide row by the gcd of its entries if nonzero
        else:
            if row[-1] != 0: return inconsistent
    return consistent

For input enumeration, use one bit for each i<j in lexicographic pair order, least significant first, with 1 meaning i→j. Apply all permutations to mark each representative's full orbit. This uses only integer checks; numerical searches were used to find candidate weights before this replay, not to certify them.

For n≥7, appending identical globally dominated sinks to the seven-site obstruction preserves the Pfaffian and the signed physical path registers outside the seven-site block. Likewise prepend sources. Thus every seven-consecutive-position window in an all-order positional bank must contain at least five read chords lying wholly in the window, whether or not one imposes bounded weights. This strengthens the prior five-window obstruction, but is not an all-order construction.
