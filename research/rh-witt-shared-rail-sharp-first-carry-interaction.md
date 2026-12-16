# Precisely when invisible Witt carries can share one unweighted return rail

The [local digit ladder](https://github.com/eliottcassidy2000/math/blob/6d16e1d2af57e159d30215de22db2308337aaaf6/research/rh-ene-witt-unweighted-digit-ladder-with-one-edge-carries.md) keeps all factor marks independent using separate return paths. [Euler's shared-return construction](https://github.com/eliottcassidy2000/math/blob/cc69679b9f6b3550d7274499c690407635025006/research/rh-witt-shared-return-linear-degree-tournament.md) reduces the graph to O(pkD) vertices for degree D and k base-p digits, but normally requires computing ordinary coefficients from Euler factors first. There is an exact initial interval on which the **entire ghost kernel**, with all factor taps independently editable, fits on just one shared return.

Use R=Z/p^k. Write each kernel element in its unique Euler form

    F(t) = product_(j≤D) (1−a_j t^j),    v_p(a_j) ≥ k−tau_j,
    tau_j = min(k,v_p(j)),

taking a_j=0 when tau_j=0. The valuations here express exactly j a_j=0, as in the [ghost kernel theorem](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/research/rh-ene-witt-tournament-ghost-and-carry-ledger.md).

**Theorem.** The raw independent factor taps can feed a shared ordinary-coefficient rail, with no mixed read, for all D strictly below the following exact threshold:

    k=2a:                     (p+1)p^a
    k=2a−1 and p odd:          3p^a
    p=2, k=1:                  6
    p=2, k=2a−1 with a≥2:      5·2^(a−1).

At the threshold exactly one pair of factor positions first interacts. This does not prevent a single rail fed by generally precomputed ordinary coefficients. It obstructs the requirement that separate factor updates feed separate additive digit taps directly.

## Pair interaction and sharpness

For two distinct positions i,j, their potential interaction can appear before truncation precisely when

    i+j ≤ D and tau_i+tau_j > k.

Indeed the lowest possible valuation of a_i a_j is 2k−tau_i−tau_j. If the condition holds, choose a_i=p^(k−tau_i) and a_j=p^(k−tau_j), with all others zero. The resulting t^(i+j) coefficient differs by exactly their nonzero product from the independently wired additive read. If no such pair occurs, every eligible product of two or more factors vanishes, because all eligible pair products vanish. The product then equals 1−Σ a_j t^j modulo t^(D+1), and a shared return rail with digit taps for the a_j reads the Euler factors without conversion. Switching one digit of one factor changes only its own directed tap.

To minimize i+j in the interaction condition, first treat unequal positive tau's. Because i≥p^tau_i and j≥p^tau_j, the closest distinct exponents with sum at least k+1 minimize the total. For k=2a this is (a,a+1); for k=2a−1 with a≥2 it is (a−1,a+1). Both minima are realized by those exact powers. With equal tau's put tau≥ceil((k+1)/2). Two distinct multiples of p^tau sum to at least 3p^tau. For odd p and odd k the minimal equal case is realized at (p^a,2p^a), and is smaller than (p^(a−1),p^(a+1)). For p=2 and odd k≥3 the unequal minimum 5·2^(a−1) is smaller than 3·2^a. For k=1 the two truncated positive exponents are necessarily both one, and the first two distinct multiples suffice. The displayed pairs are the first interacting pairs and are unique up to order. A finite scan for p=2,3,5,7 and k=1 through 9 agrees with the formula.

For general D define the **carry conflict graph** on nonzero-capacity factors j by the displayed condition. A partition of the factors into additive shared-return rails, each reading its own factors with independent slots, works exactly when every rail is an independent set. The resulting compressed determinants multiply in the ordinary Witt addition across rails. Thus the minimum number of rails *in this architecture* is the chromatic number of that conflict graph. For example modulo p² all ghost-kernel carries can be realized independently on a common rail through degree p²+p−1, and at degree p²+p exactly the pair p,p² requires a second rail.

The height comparison in Le Blanc's hexagon:2612.02867v1 concerns arithmetic tensors, not this finite carry conflict graph. No bound on the global spectral functional follows from the threshold.
