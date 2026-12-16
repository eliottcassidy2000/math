# Tensor cycles give a subquadratic carrier for the full Witt tap bank

**Proved, fixed finite modulus, simple unweighted height-layered carrier.** For every assignment of marks c_i mod m to named degrees i=1,…,D and integer L≥5, the product ∏(1−x_i c_i z^(Li)) through degree LD can be realized by one optional edge per tap and
    O_m(L D² (log log D)^4/(log D)^2)
vertices. If L=1 and i=1 is requested with a nonzero coefficient, a length-one cycle is a loop; if L=1 and i=2 or other small lengths are requested with arbitrary coefficients there may not be enough paths. The theorem as phrased thus assumes L≥5; for arbitrary L≥1 it holds for every tap with Li≥5, and on the remaining finite taps for singleton coefficients realizable by an isolated length-Li gadget. In the displayed estimate D tends to infinity.

## Girth tensor with a unit pivot

Let g=k+1≥3, P the cyclic one-step permutation of g coordinates, and T=I−P. The first g−1 rows and columns form a triangular unit matrix. Since the rows sum to zero, T has an integral width g−1 factorization by this pivot (or by writing the last row as minus the sum of the others). Thus T^(⊗b) has an integral width k^b factorization and size g^b. Its vertices are addresses in (Z/g)^b. Any off-diagonal step of its support increases at least one coordinate by one and otherwise leaves each fixed. A directed cycle of length ≤k would change each coordinate zero times or at least g times; because it has at most k steps, none can change at all. Contradiction. Thus every principal minor of order ≤k is the product of its diagonals integrally. Restrict to any N≤g^b rows and matching columns, scale columns by c_j, and reduce modulo m. This creates no new nonzero entries.

## Use degree to select the tensor depth

Put every degree i>D/g in one bank. At most k such taps can contribute below degree D. Take b=ceil(log_g N), so the width s=k^b≤k N^α with α=log(k)/log(k+1). Use [the shared-channel realizer](https://github.com/eliottcassidy2000/math/blob/9b5bfc58b6e823bcb3542d27bdd5742c68051676/research/rh-witt-sharp-layered-carrier-for-pair-visible-band.md): a factored path matrix is realized by s straight channels, one start layer, and private length-two connectors at the start and at each labelled exit, using residue representatives. The cost is O_m(LD s). [The determinant identity](https://github.com/eliottcassidy2000/math/blob/d16fb2540adf452840a2b03bbc84234bbbeffc71/research/rh-witt-modular-overlap-path-matrix-and-wrap-budget.md) verifies all switch settings. Put the remaining degrees i≤D/g on disjoint individual carriers, whose total vertex cost is O_m(L(D/g)^2) when g≤D. Disjoint union multiplies determinants and preserves grades. In contrast to a tensor on tap values, this tensor changes routing and still gives one literal switch edge per input tap.

For large D set k=floor(log D/[16(log log D)^2]). Then k≥2, and
    1−α = log(1+1/k)/log(k+1) ≥ 1/(2k log log D).
Thus D^α ≤ D/(log D)^8 for all sufficiently large D. The shared bank costs O_m(LD² k/(log D)^8), while the low bank costs O_m(LD²(log log D)^4/(log D)^2). There is no prime-side analytic estimate in this result.

## Exact cost within the freely chosen small-length convention

For an isolated i with Li≥5, the straight-channel construction with rank one realizes any c_i at cost O_m(Li); the factor pair can be (1,c_i). Its diagonal loop polynomial is exactly the required term mod m, with no other tap attached. This settles large degrees regardless of the small-length convention. In the all-unit case the remaining small taps can instead be assigned a single directed cycle when c_i=1; to enforce arbitrary marks and simple graphs without loops it is cleaner to fix L≥5.

## Reusable mechanism

Pair-visible bands previously used a smaller Pascal rank; cycle tensors are useful because their preserved mixed order can grow. The lattice address is like a guarded Zeckendorf block: preserve the named digit and its increment, not merely digit mass. The local-to-global obstruction is a carry in the product of cyclic coordinates, like the [toothpick/ordered representative cut](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/01-canon/theorems/THM-2507-truncated-radon-toothpick-tomography-and-nonaffine-root-boundary.md), but here the carry cannot happen before g steps. And as in [Sudoku’s stack budget](https://github.com/eliottcassidy2000/math/blob/887772c5c2bf4aa0fbec0690facd1b22cc746c71/research/sudoku-tiling-reports-six-ten-twelve-sharp-stack-budgets.md), global observability tells us which interactions the individual channel must distinguish.
