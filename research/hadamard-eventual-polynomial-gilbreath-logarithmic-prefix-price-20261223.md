# Lap 105: logarithmic prefix price for eventually polynomial Gilbreath safety

Cursor 000044; operational source excluded. Independent integer dynamics. Roots: [Berggren twist height sparsity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-fixed-twist-local-density-versus-height-sparsity.md), [Collatz affine height and carry debt](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-affine-odd-height-envelope-and-carry-debt.md), [common prime height blocker](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-prime-height-blocker-and-weighted-neighbor-cuts.md).

The all-degree exact polynomial cutoff of lap104 does not automatically extend past a finite anomalous prefix. The price of that prefix is quantifiable.

Suppose a positive integer tape has a(0)=1, safe left boundary, and from index ℓ onward agrees with an integer-valued polynomial of degree d≥0 with positive highest Newton coefficient C. Eventually D^d a_i=C, in fact for every i≥ℓ for which all signed difference orders are nonnegative; if the tail is already forward-difference nonnegative starting at ℓ, this holds at i=ℓ itself. The latter condition gives the exact necessity C≤2^ℓ from safe-column bound D^j a_i≤2^i. Without the monotone-difference condition shift ℓ to the first index where all forward differences are nonnegative; the bound is then on that enlarged onset. This distinction is essential, since a polynomial with early sign folds need not have constant actual d-th differences from its polynomial onset.

The bound is sharp even for arbitrary degree: the tape b=(1,2,4,…,2^(ℓ−1),2^ℓ,2^ℓ,...) is safe. Its first difference is the power prefix followed by zero tail, a fixed point. Integrate d times by ordinary cumulative sums with initial value1 at each step, so each step's absolute difference is exactly the previous positive tape. Result a is safe, agrees with a degree-d polynomial from ℓ onward, and its leading Newton coefficient is 2^ℓ. All signed differences of its polynomial tail are nonnegative there.

There is a flexible logarithmic upper bound for every C, not just powers. If safe b has b0=1 and eventual constant C starting ℓ, then (1,2b_0,2b_1,...) is safe and eventually 2C starting ℓ+1: its difference rows have form (1,2D^j b), and the initial 1 is preserved against 0/2. Also (1,2,2b_0±1,2b_1±1,...) is positive and safe, eventually 2C±1 starting ℓ+2: after one difference it has form (1,1,2Db), then (0,1,2D²b), then (1,1,2D³b), alternating. Read a signed binary expansion of C using doubling and ±1 choices. The ordinary binary rule gives ℓ≤floor(log₂ C)+popcount(C)−1; choosing nonadjacent signed digits (for odd C>1 choose ±1 making the next halved integer even) gives ℓ≤(3/2)log₂ C+O(1). Integration extends this construction to every polynomial degree d. The lower log₂ C bound is thus sharp in order even for arbitrary C.

Exact constant-tail census through ℓ6 using finite-support iteration:
- ℓ=1: 2 allowed C in [1,2^ℓ]; forbidden none.
- ℓ=2: 4 allowed C in [1,2^ℓ]; forbidden none.
- ℓ=3: 7 allowed C in [1,2^ℓ]; forbidden 7.
- ℓ=4: 13 allowed C in [1,2^ℓ]; forbidden 13,14,15.
- ℓ=5: 23 allowed C in [1,2^ℓ]; forbidden 21,23,25,26,27,28,29,30,31.
- ℓ=6: 43 allowed C in [1,2^ℓ]; forbidden 41,42,43,45,46,47,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63.
The signed-digit construction is not always optimal: C=11 is possible with ℓ4 via prefix (1,2,4,8), whereas that construction uses five positions. Enumeration is only for this eventual-constant family, no prime realization.

Finally all-prime admissibility of an eventual polynomial accumulated offset forces its top Newton coefficient 2C to contain every odd prime with an odd prime power in (D/2,D], D=d+1, by lap104 (the finite early offsets cannot undo a full wheel on the infinite tail; the proof's sample can be translated arbitrarily far by the Lucas period). So in the nonnegative-difference tail-onset model,
   ℓ ≥ log₂ C ≥ sum_{D/2<p≤D, p odd} log₂ p = (1/(2 ln2)+o(1))D.
This is a literal integral height cost for accommodating a high-degree eventual polynomial with a short safe prefix. It is only necessary for wheel admissibility, not sufficient, and no claim of actual prime-gap polynomial tails. Shannon's marked height estimates and Gauss's degree-wheel classification together motivate the separation between a finite prefix repair and a genuine all-prime cost.
