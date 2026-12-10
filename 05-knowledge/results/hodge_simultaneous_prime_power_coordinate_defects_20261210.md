# Many independent surface Hodge defects at each prime, with only two splitting slots

For every prime p and every r≥p² there is a smooth projective complex surface S and a product X of r degree-p Severi–Brauer schemes over it, with independent Brauer classes, such that in the fixed codimension

    d = p²(p−1)

the integral Hodge defect is elementary p-torsion and has dimension at least binom(r,p²) over F_p. This amplifies the [single p²-factor example](https://github.com/eliottcassidy2000/math/blob/a0ba44eda3f5917209108edc87ea79a5a3f83014/05-knowledge/results/hodge_surface_severi_brauer_defect_every_prime_20261210.md) without repeating any Brauer class. The construction realizes each coordinate detector independently. For odd p it does not classify the remaining Hodge defect directions, and implies nothing against rational Hodge.

## A single pair of global Kummer slots with independently assigned local roles

Use F=C(x,y), and the [independent-chart construction](https://github.com/eliottcassidy2000/math/tree/9b4b7211b98709a440aab05da7dbf5160be4eda2/05-knowledge/results/hodge_maximal_codimension_four_conic_defect_20261210), replacing 2 by p in the centers/selectors. Take a chart for each p²-subset T of [r], and r additional singleton charts. At chart T use Gauss coordinates (u_T,y), defined by u_T=(x−a_T)/p^c, with distinct integer centers, c>c_0>max v_p(a_T−a_U). For any list of target rational functions f_T, the selector e_T=(1+((x−a_T)/p^(c_0))^m)^(-1) tends to one at its own chart and zero at all other charts. Thus Σ e_T f_T approximates every prescribed f_T to arbitrary local precision. There are finitely many targets and charts. This works for the singleton charts too.

Construct two global rational functions U,V matching (u_T,y) at every chart, and r global classes

    α_i = (a_i,U)_p + (b_i,V)_p.

Prescribe the first slots a_i,b_i separately in each chart. For each T give the indices i∈T the whole ordered Chapman symbol family

    (u_T−a, y)_p       for 0≤a<p;
    (u_T^s y−b, u_T)_p for 0≤s<p, 1≤b<p.

Thus in either case the appropriate first slot is the displayed entry, while the unused first slot is 1. Give i∉T both first slots 1. At singleton chart i give α_i the symbol (u_i,y)_p and all other classes zero. The prescribed entries are units at their respective charts. Match to precision v(error)>2v(p); each ratio to its intended unit is then a pth power over the associated henselization by applying Hensel to X^p−ratio at 1. Consequently all these local Brauer prescriptions hold exactly.

The sum of two symbols is used because the active second slot can **change with the chart**, with no extra global Kummer costs. On a complex surface function field, each nonzero period-p class still has index p by period–index; this controls the degree of the individual model, although the displayed presentation uses two symbols.

## One cover and all local detectors

Kill the horizontal geometric ramification with one p-Kummer cover L/F as in the single-prime construction. Include the divisors of U,V and all a_i,b_i in a simple-normal-crossing divisor enlarged to a very ample one. Choose the auxiliary section nonvanishing at the crossings, rescale its ratio to the defining section by a large p-power so that it is integral at every chosen Gauss valuation, and adjoin a pth root of 1+p³ times that ratio. Hensel gives an embedding of L in every chosen henselization. The residues of all displayed constituent symbols die: ramification index p handles the components, and at a crossing the two parameters have unit product modulo pth powers over L, removing the crossing symbol. Therefore all α_i extend to a smooth projective resolution S. They admit degree-p Azumaya models by the surface period–index and reflexive-lattice argument. At singleton chart i, the symbol (u_i,y)_p is division by the residue-order argument in the single-prime proof, so each singleton detects its own coefficient. This proves independence over F_p.

The joint splitting index of all the classes is exactly p². The upper bound is immediate: L(U^(1/p),V^(1/p)) splits every displayed constituent. The lower bound holds already on each T by its henselian Chapman obstruction, which persists over every prime-to-p extension. In detail, if a common splitting field had degree of p-valuation ≤1, the Sylow reduction over the henselization gives a common splitting extension of degree one or p after a prime-to-p base change. Both cases contradict the local proof. The other factors are split at chart T.

## Independent cycle-class defects in one fixed degree

Write x_i for the fiber hyperplanes and m_T=∏_{i∈T}x_i^(p−1). The Hodge fiber lattice in degree d has coefficients divisible by p: independence of the α_i in the integral fiber derivative requires each partial derivative of the reduced polynomial to vanish mod p, and no individual exponent reaches p. In positive degree this forces zero mod p. Conversely all p-multiples pass the derivative. All p²-multiples are algebraic since the degree-p² global splitting extension permits transfer of every split fiber monomial, followed by closure over S. The kernel of the fiber test consists of algebraic classes by the surface derivative theorem. The defect is therefore elementary p-torsion.

At chart T fix rational points on all complement factors and restrict an algebraic class to the p²-factor product. Its zero-cycle degree is precisely the coefficient of m_T, since d fills the product's dimension. That degree is a multiple of p² there. Thus reading every m_T coefficient divided by p, modulo p, gives a surjection of the global defect onto F_p^(binom(r,p²)). The lifts of p·m_T split it: each is Hodge, the stated division tests are the distinct unit vectors, and multiplication by p kills every lift in the defect. For p=2 the indicated monomials already constitute the whole fiber basis in degree four, recovering the exact maximal dyadic result. For p>2 other exponent patterns exist and are not claimed algebraic or non-algebraic here.
