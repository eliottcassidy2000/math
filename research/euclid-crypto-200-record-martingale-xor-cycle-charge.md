# Record-minimum martingale with exact binary overlap charge

2026-12-23, sequential rotation 3/223, dedicated [note 200](https://github.com/anthropics/crypto-notes/tree/main/notes/000200-adaptive-coin-flipping-bound), tree da5f381cb3944f911c5d4eb5b0288556fd4ec945. Read README, intro, idea, suspicion, proof, and references. Its source reports Lean verification, not independently rebuilt here. We use its record-minimum potential as pure probability and apply it to finite formal parity trees and cellular automata, not to a protocol or adversarial implementation.

## 1. General tangent potential and exact record-loss budget

For any positive martingale L starting at 1, put m=min_{s<=t} L_s. For 0<alpha<1 define
`Phi_alpha(L,m)=(1−alpha)m^alpha+alpha L m^(alpha−1)`.
This is the tangent line to x^alpha at m. With m fixed it is affine in L; at a new record L'<m the tangent value exceeds the new value L'^alpha by concavity. Thus Phi is a nonnegative supermartingale. The exact deficit at a new record is
`B_alpha(L',m)=(1−alpha)m^alpha+alpha L' m^(alpha−1)−L'^alpha`.
It is zero otherwise. At alpha=1/2 it equals (sqrt(m)−sqrt(L'))²/(2sqrt(m)). Writing u=log(L/m) gives Phi_alpha=L^alpha[(1−alpha)e^(−alpha u)+alpha e^((1−alpha)u)]; the bracket is cosh(u/2) at alpha=1/2, the source's form.

For multiple named registers updated one at a time, the product is a supermartingale even when the choice of next register depends on all past steps. Conditional expected loss equals the record deficit times the product of the unchanged potentials. That gives exact accounting: expected product plus sum of expected weighted record losses equals the initial product. Independence of the named registers is *not* needed for sequential fair updates.

## 2. Simultaneous XOR updates: exact repair factor

The source's one-register-at-a-time hypothesis matters when overlapping cellular-automaton masks are read simultaneously. At a fixed stage let X be a fresh uniform vector of r bits. Each updated register i has a nonzero named address v_i∈F2^r and phase b_i; s_i=(−1)^(v_i·X+b_i). Multiply L_i by 1+s_i/2 (the two factors 1/2 and 3/2). With the old minimum held fixed the new potential is
`tildePhi_i=Phi_i(1+a_i s_i), a_i=alpha L_i m_i^(alpha−1)/(2Phi_i)`,
where 0<a_i<=1/2. Define D=prod_i Phi_i and let K be the binary kernel consisting of subsets S with XOR_{i∈S} v_i=0. Then the conditional expectation **before** resetting minima is exactly D C, where
`C=sum_{S∈K} (-1)^(sum_{i∈S}b_i) prod_{i∈S} a_i`.
Proof: expand the product; every nonzero character averages to zero, including arbitrary repeated masks. The factor C is strictly positive since every individual factor 1+a_i s_i is. Resetting new minima lowers the product pointwise; the expected difference is the nonnegative record loss. Hence after each stage divide the product by the accumulated predictable factors C (not their independent-bit approximations). The corrected process is a nonnegative supermartingale; expected loss plus remaining expected corrected product is conserved exactly. At a stage with all L_i/m_i>=2 no minimum resets, so the conditional expectation formula is an equality and the repair is sharp for that named panel.

Independent address vectors give C=1. A single binary circuit of rank r−1 on r addresses gives C=1+(-1)^sum(b_i) prod_i a_i, even if every proper subset is independent. This is a genuine first missing interaction. For a common alpha=1/2, L/m=2 all i, a_i=1/3. Thus a triangle circuit yields 1±1/27; a pentagon, 1±1/243. No reset occurs in either case. If the phases oppose the circuit product, the sign flips, not just the total number of sites.

## 3. Exact graph and Rule90 instances

For an edge ij of an ordinary graph on binary source sites, put v_ij=e_i+e_j. Kernel K is its binary cycle space, since vanishing XOR precisely means even incidence at every vertex. The conditional factor is its signed weighted even-subgraph polynomial. In a cactus (edge-disjoint simple cycles) C factors into one (1+sign_C product_C a_i) per cycle; bridges do not contribute. A theta graph has three nonempty cycle words C1,C2,C1△C2, so its factor is 1+w(C1)+w(C2)+w(C1△C2). In particular two triangle loops sharing an edge have a real fourth-order term, not the product of two third-order factors (the shared edge cancels, not squares). Attaching a triangle and pentagon at a vertex gives independent cycle factors; attaching along an edge gives a six-edge mixed term. This is an exact triangle-to-pentagon dictionary in a sparse piece of the tournament edge carrier.

Rule90 on a binary seed line assigns a linear form to every cell. Parent pair and their XOR child form a triangle circuit; three distinct addresses and every pair independent still produce the 1±1/27 factor at the calibration above. A whole single time-row of finitely many distinct cells on the infinite line has independent masks (nonzero shifts of a nonzero Laurent polynomial, whose linear combination cannot vanish in the integral domain F2[z,z^-1]); duplication or mixed-time masks may have dependencies. Every finite mixed set is governed by the full kernel K above, not merely the number of overlaps. Gilbreath's reduction modulo 2 uses the same stencil, but actual prime gap inputs are not independent fair bits. The formula is therefore a controlled parity-board identity, not a proof of Gilbreath.

## 4. Collatz first-hit transfer and limit

For the shortcut Collatz parity morphism x→x/2 if even, (3x+1)/2 if odd, every t-bit itinerary corresponds to exactly one starting residue mod 2^t: induction on t uses that the two representative lifts differing by 2^t lead to states differing by the odd factor 3^(number of odd steps) at time t. On uniform residue cylinders, successive formal multiplier bits are independent fair. The homogeneous multiplier L=3^(odd count)/2^t is therefore a martingale for this finite parity model. Its running minimum is a first-crossing mark, not determined by the endpoint. Split the trajectory into named predictable rails; one-coordinate updates satisfy the exact record-deficit accounting above. For intentionally coupled formal rails whose next signs are fresh linear masks, the graph/code charge gives the exact correction.

The inhomogeneous Collatz carry changes the true height; averaging residues or using coupled artificial parity models does not justify a deterministic first drop for every positive integer. The proof establishes an exact way to budget *what would have to be paid* when merging correlated charts, not a proof that the carry is small or that every orbit descends.

## Replays

For common a_i=1/3, multiply conditional factors by 3^m and enumerate all X exactly. Compare sum over 2^r possibilities with 2^r times sum over the kernel, weighting S by 3^(m−|S|) and its phase sign. Checked every retained subset and every phase assignment among all ten pair addresses of K5 (3^10=59,049 cases) and among the seven nonzero addresses of F2^3 (3^7=2,187). All 61,236 integer identities agree. For record resetting the tangent inequality is deterministic, so it needs no numerical approximation.

## Archive and peer connection

* [Anisotropic erasure product martingale](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/geometric-residual-banks-anisotropic-erasure-product-martingale.md): previous named residuals used one-at-a-time independent renewal. The new exact kernel charge diagnoses simultaneous dependence.
* [Rule90 conditional fluctuation and Frobenius triple](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-hole-budget-martingale-fluctuations.md): old third moment came from translated triples; here a single mixed-time triple changes an entire multiplicative conditional expectation.
* [Collatz affine height and carry debt](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-affine-odd-height-envelope-and-carry-debt.md): actual marked height envelope is affine and must retain its inhomogeneous term, which the formal martingale does not control.
* Peer [cyclic-triple cut spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1797990704900869) identified cuts as a Walsh carrier; our even-incidence kernel is the complementary cycle space. The triangle-pentagon distinction gives a concrete local charge for overlapping named pieces, rather than assuming the separate marks are independent.

Next rotation index 201. Mathematical follow-up: stratify finite Rule90 mixed time supports by minimum dependence size, and bound the signed even-subgraph charge uniformly for specific overlap geometries. 
