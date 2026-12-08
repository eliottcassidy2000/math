# The fifth-power tower on the Collatz clock and the 8–9 second harmonic

This extends the [mod-19 Collatz clock](../collatz_19_tournament_six_seven_gate_20261208/README.md), [golden-quintic Moore calculation](../golden_quintic_moore_simplex_dimensions_20261207/README.md), [simplex reciprocal splits](../dyadic_simplex_rank_splits_20261207/README.md), and THM-4510's square-sum reflection picture. The supplied December 2026 preprint *An Upper Bound for the Second Harmonic of the Zeros of the Riemann Zeta Function* is used in its stated conditional form (RH and Dirichlet GRH).

## The three different returns

Use the shortcut branches E(x)=x/2, O(x)=(3x+1)/2 as affine permutations modulo odd m. Their natural charts have origins 0 and −1 respectively. The identity

    O^k(x)+1 = (3/2)^k(x+1)

gives O³(x)−x=(19/8)(x+1). So the least global odd-letter return modulo 19 is already 3, while E has least period 18: 2⁹=−1 and 2⁶=7≠1 modulo 19. E⁶ is multiplication by 11, a 120° rotation on the unit hexagon. A common k-step return on all residues exists exactly when m divides gcd(2^k−1,3^k−1). The maximal odd common-return moduli at k=6,18 are 7,133. For the second equality 2¹⁸−1=3³·7·19·73 and 3⁶≡−1 modulo 73. These are uniform modular return tests, not certificates of actual all-odd or all-even itineraries for arbitrary integers.

Put x=2^t modulo 19 for the 18 nonzero residues. **The square-sum endpoints are five ticks apart:** 8=2³, 9=2⁸, and multiplication by 2⁵≡13 sends 8 to 9. On the whole 18-clock that fifth advance is a permutation, with inverse exponent 11 modulo 18; it is not a five-cycle. In the Euclidean simplex on all 19 residue labels, the centered affine dimension is 18, but the nonzero orbit on its own spans dimension 17. Under doubling the centered 18-dimensional permutation representation has one fixed line (zero-versus-orbit contrast), one alternating line, and eight real Fourier planes. Thus the period and the original degree-18 simplex rank can use the same labels without being the same invariant.

## Where literal pentagons live

Take m_r=19·5^(r+1) and advance by E¹² on its units. On the 19 component its order is 3. On the 5-power component it is a generator of the principal units: 2¹²−1=4095 has 5-adic valuation 1, so the least order modulo 5^(r+1) is 5^r. CRT gives an orbit of length 3·5^r on every unit, and reduction to the previous level collapses exactly five equally spaced states per fibre. Locally over each lower address the kernel action is a genuine pentagon. Equivalently, if the root-of-unity coordinate upstairs is u, the previous-level coordinate is u⁵, and for the unoriented trace x=u+u⁻¹ the induced map is

    D₅(x) = x⁵ − 5x³ + 5x.

The map on oriented phases is five-to-one; after identification of u with u⁻¹, exceptional fibres over self-inverse phases must be counted separately. The real golden branch x_r=φ^(2/5^r)+φ^(−2/5^r) obeys precisely the same recursion D₅(x_r)=x_(r−1) with x_0=3. This is a shared transfer formula, not an identification of real golden units with Collatz residues. The pure 19-power tower cannot supply a 5-fibre: its unit-group order has only primes 2,3,19. A first-depth version preserving the six-step tempo uses m=19·31; E⁶ has order 15, since 2 has order 5 modulo 31. This 15 is a closed orbit, not the open square-sum path.

## The square-sum chain is a punctured clock

On Z/16 use reflections R₉(x)=9−x and R₀(x)=−x. Starting at 8 and alternating R₉,R₀ gives

    8,1,15,10,6,3,13,12,4,5,11,14,2,7,9,0.

The two-step move is translation by −9, a unit mod 16. R₀ fixes the full path endpoints 8 and 0; R₉ has no fixed points. Before the last step all sums are 9,16,25; the extra step 9→0 also sums to 9. Puncturing 0 leaves the 1..15 chain, and makes 9 the endpoint opposite 8. This gives two interpretations of the same pair: consecutive endpoints on the *label* circle mod 16, but five ticks apart in the *discrete-log* clock mod 19. The change of coordinates is not a dynamics conjugacy.

For v_x=exp(2πix/16) on x=1,...,15, squaring gives the map x mod 8: a single representative 8 at 0, two in every other bin, and 9 identified with 1. Fourier orthogonality gives sum(v_x)=sum(v_x²)=−1, so the normalized second harmonic is −1/15. The Gram matrix of v and its conjugate has diagonal 15 and off-diagonal −1, with eigenvalues 16 and 14. This is an exact second-harmonic fold, not the source of the analytic 8/9 bound. On the unpunctured 18-clock the corresponding square map instead folds 18 phases onto nine equally occupied bins; on the orbit of E⁶ (three phases) the second harmonic still sums to zero, whereas the fixed-return O⁶ orbit has normalized second harmonic 1. So the second harmonic reports a genuine difference between the two return modes.

## What the Riemann paper actually transfers

The second harmonic is a single sum over zeros, not Montgomery pair correlation. Section 2 compares A=Σv conjugate(P) with B=ΣvP. If the phases lie on a half-spacing lattice, v runs along a single line through the origin and |A|=|B| for every probe. The proof breaks this equality with arithmetic: the Dirichlet-polynomial probe captures asymptotic energy fraction θ² at length T^θ, while its reversed correlation is smaller by Möbius cancellation. The length barrier θ<1/3 yields 1−(1/3)²=8/9. The square-sum chain's normalized −1/15 instead comes from deleting one state from a uniform phase clock.

There is also a literal rational twist from the two endpoints. For a reduced rational h/k, the leading coefficient in the paper's rational first-harmonic probe is proportional to μ(h)√(h/k)/φ(h). Both ratios 9/8 and 8/9 are therefore blind at leading order when used as a **single** first-harmonic probe (the two numerators are prime powers with exponent at least two). Nevertheless the multivariate rational-twist argument in Theorem 3 gives its conditional 8/9 bound for the second harmonic at x=9/8 or x=8/9. This is a concrete example of the same distinction made by the metagraph work: a coordinate can be invisible to a direct readout without being invisible to a bank of translated probes. The constants and zero-distribution result do not follow from the finite clocks.

Run the companion replay.js for the finite modular, reflection, folding and return checks.
