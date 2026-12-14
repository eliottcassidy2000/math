# Strong integer Hall hardness with a Hamiltonian outer cycle

The [subcubic integer reduction](https://github.com/eliottcassidy2000/math/blob/bb0a6dd94bf04ccc67244a615cd1c3c66e02def2/research/erdos600_hall_strong_subcubic_outerplanar_20261214.md) used pendant paths for the norm, losing Hamiltonicity. One parity bit per terminal removes every pendant: **the strongly NP-complete threshold-one problem persists on 2-connected subcubic Hamiltonian outerplanar graphs, with exactly two positive integer incidences per row and an unweighted source norm.** In particular there are no unary exits, parallel rows, articulation vertices, or exponentially large coefficients.

## Set both wells to multiples of four

The two-well formula from the earlier construction works for any 1<=r<=s. Use r=4, s a multiple of 4, and m=(r+s)/2. For d>0, let a=m+d, b=1+d, c=-(1+m). After switching the interior sign the gate cost is

    a|x-z| + b|y-z| + c|z|
      + |r x+y| + |s x+y| + (r-a)|x| + (1-b)|y|.

For x=1 and y=-t<0, the first three terms have baseline a+bt at z=0, and alternatives -2m and -2t relative to that baseline. Including the remaining terms gives min(|t-r|,|t-s|). For x,y>=0, the d=0 minimum is r x+y, by the triangle inequality in the interior and equality at z>=max(x,y). Restoring d costs at worst d(x+y), so it remains strictly positive for a nonzero pair if d<1. At x=y=0 the cost is 2d|z|. Thus the zero choices are precisely y=-r x,-s x, with no hidden interior zero. As before one can double the existing row for s to force just that choice.

For an Exact Cover by 3-Sets instance make one choice gate with s=4 times the prime product of each triple. Build a parallel reference rail, with a deterministic gate at s=4p for each universe prime p. Pad the shorter rail by gates with r=s=4 so they have exactly the same number of gates. Therefore both transmit the same baseline power of 4 and the same sign, and their joint nonzero zero test is exactly exact cover. Every ratio is polynomially bounded. In particular no row encodes the potentially huge total product.

## Make the cohort mass and the physical site count have the same parity

Use the same Hamiltonian fork skeleton. At each port the terminal and its four chain copies all have equal magnitude under coherent copying. The interior originally has just one site. We will give **each site exactly one** unit in the source norm, adding sites only by subdividing boundary edges in pairs.

Clear denominators by scaling the entire old gate expression by 33. Choose d=D/33 with D=5 or 6. The required aggregate source masses contributed per gate are

    at the first port: 33(m-r)+D;
    at the second port: D;
    at the interior: 33(1+m).

These are integers. Because r,s are multiples of 4, m is even. Hence the interior mass is odd and each port mass has parity D. Along each rail alternate D=5,6, starting with opposite values on the two rails. Two consecutive gates therefore give opposite port parities at an internal terminal. The shared rail endpoints also see opposite parities, because the rails have the same length. Each terminal's total mass is thus odd. Its initial cohort consists of itself and four copies for each of its two incident gates (nine sites), and the two masses sum to at least eleven. Each terminal cohort and each interior cohort therefore needs an **even, nonnegative** number of additional sites.

For a terminal cohort, add the required number along an existing equality-chain edge on the outer boundary; an even number of new sites keeps the original endpoints' relation. For an interior cohort, break one of its incident boundary rows at the interior and put its lost incidence on the last of the new alternating copies. Keep that physical row with the same coefficients, and insert a chain of copy rows between the original interior and that last site. Again the number added is even, so the last copy has the original sign in a coherent assignment. This introduces only degree-two vertices, and every new site lies on the same outer Hamiltonian cycle. The existing chords stay disjoint or nested. The graph remains simple, outerplanar, and of maximum degree three.

## Exact forcing and integer bit bounds

Take each cohort's old terminal or old interior as its independent representative. All its other sites must alternate along a copy tree in a coherent assignment. Give every copy edge the row M|X+Y| for a single integer M chosen larger than the number of all sites plus the sum of all positive coefficients in the non-copy rows. Here the number of sites is already determined by the masses and does not depend on M. For an arbitrary assignment let E be the total absolute error across copy edges. Each site differs from its coherent value (holding representatives fixed) by at most E via the tree telescoping bound. Consequently the original row part minus the unit source norm is at worst its coherent value minus (M-1)E. The actual copy rows add ME. This proves the objective is nonnegative everywhere and that a zero must be coherent. On coherent assignments the norm masses are exactly those in the scaled two-well objective. A nonzero zero is therefore exactly the same witness as on the two rails. There are no unary output rows at all.

All incidences, masses, copy counts, and M are polynomial in the original Exact Cover by 3-Sets instance. The NP certificate and the promise that the ratio is at least one are inherited from the [original width-two theorem](https://github.com/eliottcassidy2000/math/blob/ce813fd5d68d343f325d46d0b4e7c6a2b16ac536/research/erdos600_hall_width_two_np_complete_20261214.md). The outer polygon with its noncrossing chords yields an explicit width-two decomposition by triangulation. This settles the exact decoder within the stated restrictions, not the Erdős #600 extremal problem.
