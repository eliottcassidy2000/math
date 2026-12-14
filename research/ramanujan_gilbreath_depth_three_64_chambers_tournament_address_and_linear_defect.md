# The 64 actual depth-three fold chambers: tournament addresses, octahedral geometry, and a rank-25 defect

At depth three keep all six genuine nonnegative fold outputs (three, then two, then one), and use the exact divided-Frobenius ideal on each physical comparison facet. The **64 physical order chambers** have the same six-bit addresses as all labeled four-vertex tournaments by marking each comparison with the endpoints of its input support. This is an exact bijection of addresses, **not** a graph isomorphism: the physical chamber graph is cubic with **96** edges, while the one-arc tournament edit cube has **192**. Its linear integral simultaneous-gluing defect is exactly **Z²⁵**, independently of any bad-prime thickening in higher degrees. Thus at least 25 added linear marks are necessary for a repair preserving the full edgewise information. We do not show that this many suffice for a higher-degree repair.

This extends the [actual depth-two octagon and its integral repair](https://github.com/eliottcassidy2000/math/blob/428e54b28be91dfd27b5b5014e5a28f79acf9a12/research/ramanujan_gilbreath_octagon_sharp_degree_four_all_integral_certificate.md), and distinguishes the [formal independent-cube count](https://github.com/eliottcassidy2000/math/blob/0844b7b43a4ac0045244fd7cc5a40967d6cebb77/research/independent_fold_cube_sharp_mixed_generator_count_20261214.md) from actual neighboring comparisons. No equality with a separate 64-tiling system or an estimate on the integer prime wall is claimed.

## 1. Physical fan and the four-vertex address

Remove the common translation of the four raw inputs and write the three consecutive signed increments as x,y,z. On an open orthant let A=|x|, B=|y|, C=|z|. The three remaining comparison walls on the two lower rows are given by
     
    A−B, B−C, and |A−B|−|B−C|.
     
The last equality is (A−C)(A+C−2B)=0 because it compares the squares of two nonnegative magnitudes. If B is smaller than both A,C or larger than both, the final comparison is specified by A vs C. If B is strictly between them, it is specified by their midpoint vs B. Hence all eight strict lower sign assignments occur in each orthant (there are two choices for each combination of the first two lower signs). The three original signs give eight orthants, hence all 64 six-bit words.

The comparison using raw inputs i through j is addressed by the unordered pair {i,j}: orient that edge according to the sign at the comparison, using the forward reference convention. These are the six distinct pairs on four positions, so all labeled K₄ tournaments occur. The labels do not turn every one-bit change into a shared physical wall.

A spherical section of the orthant fan starts with the boundary of an octahedron. Its eight faces are the sign orthants. In the closure of each octant, all four magnitude planes A=B, B=C, A=C, A+C=2B contain the interior ray A=B=C. To find the outer fan, subtract the smallest magnitude from all three entries. This keeps the four linear forms unchanged and sends the point to the boundary of its magnitude octant. On the sides:
     
    A=0: cuts B=C and 2B=C;
    B=0: cut A=C;
    C=0: cuts A=B and A=2B.
     
Thus its spherical face has eight boundary segments (3+2+3), each coned from the interior ray. It is triangulated by the eight real chambers, each with exactly two inner facets and one orthant-boundary facet. Neighboring sign orthants have the same cuts along the common coordinate plane, so these triangulations glue. This gives 64 triangular regions and 96 physical facets, including 64 inside orthants and 32 on their boundaries. The 34 rays are 8 centers, 6 original coordinate rays, and 20 subdivision rays (eight on A=0 across signs, four on B=0, and eight on C=0). As a check, 34−96+64=2.

The actual apex collapses the 64 chambers to just **12 distinct signed linear forms**. When B is extreme they are the four forms ±x±z; each occurs on eight chambers. When B is in the middle they are the eight forms ±x±2y±z; each occurs on four chambers. This is another quotient, not forgetting physical adjacency or the inner magnitudes.

## 2. Linear integral gluing

For each physical facet let l be its primitive integral normal. Degree-one compatibility for the true marked repair is exactly that the linear jump belong to 2Z·l. Every genuine output is continuous across the facet and is the same linear form modulo 2 in every chamber (replace each absolute value by its Pascal difference in characteristic two). Its jump is therefore an even multiple of l. Conversely the earliest comparison changing across this facet gives jump ±2l in its own output: it is an axis fold, a fold across A=B or B=C, or the last comparator across one of the two primitive diagonals. All further divided relations have higher total degree, so cannot alter the linear jump group.

After ignoring the common translation coordinate, the rational rank of the compatible linear sections is 34. Indeed, in each simplicial three-dimensional cone, any assignments to its three noncollinear rays give a unique linear form. Gluing along a facet means agreement on its two rays. Global choices are therefore exactly one scalar per ray. The integral jump restrictions are a lattice of full rational rank (clear denominators and multiply by 2), so the compatible integer lattice is free of rank 34.

The true marks generate a primitive linear subgroup of rank 9: three diagonal increment coordinates and six actual outputs. To prove primitivity, first subtract the value on a fixed reference chamber to split off the diagonal subgroup. For the remaining lattice, use the integer jump coefficient in units 2l at six selected facets, one for each output. Choose one genuine axis facet for each first row output, one facet in an orthant of type A=B and one of type B=C for the second-row outputs, and one generic apex-only facet. Order the selected facets and their outputs by row. An earlier output does not jump at a later-row facet; different outputs of the same row do not jump on each other's selected facets. Each matching jump is ±1 in the chosen units. The six-by-six evaluation matrix is triangular with determinant ±1, hence gives an integral retraction onto the marked subgroup. It follows that the entire degree-one quotient is free of rank 34−9=25. Adding the common translation changes both ranks by one, not the quotient.

Multiplication and divided operations cannot create a fresh homogeneous linear direction from lower-degree marks. Thus this quotient gives a sharp count for linear repair alone (choose a basis of 25), and a lower bound for any all-degree repair. The much smaller adjacency graph already cuts the required linear book-keeping well below what a six-switch formal cube could suggest. The next test is the integral quadratic defect on this real triangulated sphere and whether its extra directions are localized on particular groups of rays.
