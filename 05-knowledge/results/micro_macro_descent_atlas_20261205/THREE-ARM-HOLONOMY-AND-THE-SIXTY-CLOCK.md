# The three-arm phase, degree-four tournament holonomy, and the 60-clock

This continues the [twelve-repair trade](SEVENFOLD-SQUARE-RIGIDITY-AND-THE-19TH-RECORD.md), the [three-arm incidence carrier](NINE-REPAIRS-FIFTEEN-ORBITS-AND-TOURNAMENT-COMPOSITION.md), the [Golay erasure note](GOLAY-BOTT-AND-THE-PRECISION-SAFE-INFINITE-TOURNAMENT.md), and the [Pisano half-turn](https://github.com/eliottcassidy2000/math/tree/f46283957cc7dabb58d0b1baf7bdad882ec76839/05-knowledge/results/pisano_5_15_25_decimal_half_turn_20261202).

## 1. A literal tournament contact cube for the twelve-member trade

The repaired paths have an arm \(i\) and two binary readings \((s,t)\); append a third \(u\) with \(s+t+u=b_i\bmod2\). The two versions use \(b=(0,1,0)\) and \(b'=(1,0,0)\). Encode the one-hot arm mark by three binary contacts \(x_1,x_2,x_3\), and write the three flags as \(z_1,z_2,z_3\). These are **the six edges of a rooted tetrahedron**: three edges to the root select the arm, and three opposite triangle edges record the flag bits relative to a directed-triangle baseline. The two 12-board sets are trades in genuine labeled tournaments. They are isomorphic under a cyclic permutation of the arms; a comparison must use the common arm address rather than quotient each side independently.

Write \(\chi_i=(-1)^{x_i}\), \(\kappa=(-1)^{z_1+z_2+z_3}\). The signed indicator difference is exactly
\[
f=(\mathbf1_{x=e_1}-\mathbf1_{x=e_2})\kappa
=\tfrac14(\chi_2-\chi_1)(1+\chi_3)\kappa.
\]
For the intrinsic edge-flip Laplacian \(L=\sum_{e}(I-F_e)\), where \(F_e\) reverses arc \(e\), the Walsh character \(\chi_S\) has eigenvalue \(2|S|\). The operator is independent of the arbitrary choice of arrow baseline and commutes with all relabelings. The formula for \(f\) gives precisely two grade-four and two grade-five coefficients of magnitude \(1/4\); each grade carries squared mass \(1/8\) in the uniform law. In particular \(\|e^{-tL}f\|_2^2=(e^{-16t}+e^{-20t})/8\). Every marginal on at most three contacts is blind; exactly the four-contact probes consisting of the triangle plus star edge 1 or 2 give detection at that depth. This supplies a frequency-level explanation rather than just a list of successful probes.

Conditioning instead on having exactly one star bit gives the clean product \(C_3\times\{0,1\}^3\). Cyclically rotate the arms by \(R\), and let \(F_j\) flip the flag on the indicated triangle edge. Then
\[
\mathcal P_{\rm rel}
=\left(I-\frac{I+R+R^2}{3}\right)
 \prod_{j=1}^3\frac{I-F_j}{2}
\]
is the orthogonal projector onto the nonconstant arm sector tensored with the three-flag parity. Though the individual flag flips are permuted under arm rotation, the product commutes with rotation. The operator is canonical on the marked contact data (switching the orientation of the arm clock does not change the averaging projector). In this product chart the contrast has one Laplacian eigenvalue \(3+6=9\); the physical cube has grades 4 and 5 because the arm uses a redundant one-hot encoding.

## 2. An intrinsic rooted detector, and exactly which forgetting breaks it

Let \(\xi_i\) be the sign of the star comparison at arm \(i\), \(\bar\xi=(\sum_i\xi_i)/3\), and let \(\kappa_A=s_{12}s_{23}s_{31}\) be the ordered product of the three skew arrow signs on the arms. Ordering the arms reversely changes the sign of \(\kappa_A\). Thus
\[
W_r(T)=\kappa_A\sum_i(\xi_i-\bar\xi)e_i\ \otimes\ (e_1\wedge e_2\wedge e_3)
\]
is independent of the naming/orientation convention: the wedge changes sign at the same time. It is a covariant vector on a rooted tournament, not a scalar attached to the unmarked class. Its coefficients are pure Walsh grade four and it is unchanged by reversing all arcs (both factors change sign). With \(\xi_i=(-1)^{x_i}\), a uniformly chosen arm of one of the trade families gives average \(-\frac23\sum_i(-1)^{b_i}(e_i-\frac13\mathbf1)\) in the oriented line. The difference of the two expectations is \(-\frac43(e_1-e_2)\) in a common frame. An inner product between two such vectors in the same transported frame measures relative phase without selecting a scalar orientation of the wedge.

Two non-obvious limitations are exact.
* **Cut-switch averaging kills the entire trade.** Averaging over all cut switches preserves a Fourier character only if its support is Eulerian: the sign of a cut switch is the product of its vertex signs to the powers given by support degrees. Our support is always the triangle plus one or two star edges, and at least one leaf then has odd degree. Thus all switching-class observables agree on the two trade measures. Converse alone preserves the lower signal; switching does not.
* **Every simple-path probability is unchanged, even after padding by fixed outside edges.** An ordered simple path cannot contain all three edges of the arm triangle. Its indicator therefore pairs to zero with \(f\), which averages to zero over each unread triangle edge. This holds for endpoint-restricted paths too and shows this placement is invisible to any expected Hamiltonian count. The conclusion holds with extra randomly oriented arcs if their law is independent of this trade. The support geometry matters: a parity placed on a spanning path can change the Hamiltonian mean, as in [the earlier Golay octad](ZECKENDORF-SELECTORS-PROJECTIVE-FOUR-AND-MATHIEU-PALETTES.md), whereas a parity containing a cycle cannot be contained in any tested path. It would be useful to choose a different, Eulerian parity placement if switching-class observability is required.

## 3. The Golay octad is the coupling of two four-probe readings

Split an octad into any disjoint four-contact blocks \(A,B\). Its projection from the Golay code is uniform even parity, as in the erasure proof. Relative to the full eight-cube its density is \(1+\chi_A\chi_B\). Each four-contact block is exactly uniform by itself and both marginal parity means vanish, yet \(\mathbb E(\chi_A\chi_B)=1\), versus zero under independent contacts. This decomposition of degree eight into two degree-four readings is a bilinear covariance, not a claim that the whole octad supplies a canonical choice of four-and-four split. If embedded as two rooted tetrahedron phase tests (each with a triangle and one star edge), the coupling is path-invisible; if embedded as one length-eight path it is not. Same weight, different shape of support.

## 4. The rational three-cycle and the genuine 60 harmonic

Let \(a=(-7,5,-1)\) in the forward order of the rational orbit \(a/4\) under \(t\mapsto t^2-29/16\). Its centered vector is \(a+1=(-6,6,0)\), the same arm contrast up to scale and reversal. The nonlinear update is exactly \(a_i^2-25=4(a_{i+1}+1)\) on this orbit. Thus subtracting the mean and dividing by 4 turns the square on these three known values into the cyclic shift of their nonconstant \(C_3\) mode. The reflection \(a\mapsto-2-a\) swaps \(-7,5\) and fixes \(-1\); together with the shift it generates the dihedral action on the three arms.

The old Fibonacci **period 60 modulo 10** has the exact decomposition into orders 3 and 20 for the Fibonacci matrix \(Q\) modulo 2 and 5. \(Q^5=3I\bmod5\), where 3 has order four; this is the old “dressed pentagon” rather than an element of order 60 in \(A_5\). A genuine harmonic bridge uses the quartic character \(\chi\) of \(\mathbb F_5^\times\) with \(\chi(3)=i\), extended by 0, and \(h(k)=\chi(F_k\bmod5)\). Then \(h(k+5)=i h(k)\) and \(h\) has exact period 20 (its zeros are exactly multiples of five). On \(C_{20}\) it has Fourier support only at \(j\equiv1\bmod4\), with some \(j\not\equiv0\bmod5\), otherwise it would be a single character with no zeros. Multiply \(h(k)\) by the centered three-arm wave \(g(k\bmod3)\). Its \(C_{60}\) frequencies are \(3j\pm20\); the stated \(j\) gives a primitive frequency, since it is coprime to 2,3,5, and the contributions with different \((j,\pm)\) cannot collide by CRT. The product genuinely requires the entire period 60. Replacing the quartic character by its square retains a two-tone sign reading and yields period 30, not 60. This is an explicit loss induced by throwing away the fourth phase.

The other **60** is the half-return of the *120*-clock mod 30: \(Q^{60}=11I\bmod30\), since this is \(I\bmod10\) and \(-I\bmod3\). It exchanges 5 and 25 and fixes 15, exactly the rational reflection on the old three positions under the affine correspondence \(a\mapsto 15+\frac53(a+1)\). This identifies the involution, not the whole noncommuting dihedral orbit with one clock shift. On the 120-cycle the sign reading supported on those residues is half-period odd, so its Fourier indices are odd. Meanwhile the divisor-chain 60 supplies a \(3\times2\times2\) *address space*, not a cyclic dynamics. Finally the [earlier Pisano fixed-point family](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/16/2/96941/on-arithmetical-functions-related-to-the-fibonacci-numbers) explains the separate \(12\cdot5^j\) phenomenon when appending a zero. Thus the three phase mechanisms are comparable by projected observables, not by numerically identifying all their “60” readings.

Exact checks: on the six-cube the only nonzero Walsh masks for the trade, taking the three star contacts as the low bits, are \(57,58,61,62\) with coefficients \(-1/4,+1/4,-1/4,+1/4\). A 120-term Fibonacci recurrence confirms shift-by-60 multiplication by 11 mod 30 and counts \(6,4,6\) on \(5,15,25\). All statements above are also derived without those enumerations.
