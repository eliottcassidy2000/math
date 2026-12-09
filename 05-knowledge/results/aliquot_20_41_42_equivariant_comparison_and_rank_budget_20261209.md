# The 20–41–42 completion: divisor balance, an equivariance defect, and a rank budget

**PROVED:** uniqueness of the joint completion in the balanced divisor family; a sharp obstruction to fitting the 41-clock into the 42-cell divisor grid; an optimal rank bound for a finite-order comparison recording cyclic multiplicity; and a contrasting logarithmic-rank bounded-norm integral presentation. A finite comparison laboratory, not an absolute shtuka or a height-conductor theorem.

**Inheritance.** Follow the [20 aliquot square and the 42-strip](micro_macro_descent_atlas_20261205/ALIQUOT-20-PROJECTIVE-400-AND-FERMAT-32.md), [the F=U+S convention and ten-letter grammar](trijection_reset_20261020/arithmetic.md), [the Fano seven-divisor chart](source_sink_fano_seven_divisors_20261201/README.md), [the six-input associahedron with 42 vertices](mac_lane_six_functions_quartet_ports_20261208.md), and [the 41-clock with marked hexad phases](aliquot_mathieu_mod19_phase_and_integral_lift_20261209.md). The same-frame hostile from [the integral lift](same_frame_integral_lift_height_dichotomy_20261209.md) and the [Tate component lattice](elliptic_integral_comparison_tate_isogeny_20261209.md) suggest testing a low-norm **comparison arrow**, rather than inferring one from equality of sizes. For genuine cyclotomic–Frobenius gluing, compare the [Habiro ring construction](https://arxiv.org/abs/2412.04241) and its [q-Hodge developments](https://arxiv.org/abs/2510.04782); the finite packet below is not identified with either construction.

## 1. Where the two completions coincide

Let \(m=p^e q\), with distinct primes \(p,q\) and \(e\ge1\); let \(r\) be a prime coprime to \(m\). The divisor-sum square condition forces
\[
       \sigma(mr)=\sigma(m)^2\quad\Longleftrightarrow\quad r=\sigma(m)-1 .
\]
Demand also that \(2\) modulo \(r\) have order \(m\). Before any residue computation, this implies \(m\mid r-1 =\sigma(m)-2\). In the whole two-prime family this weak condition already forces
\[
            p=2,\qquad q=2^{e+1}-3,\qquad \sigma(m)=2m+2,\qquad r=2m+1.
\]

To prove the reduction, put \(A=p^e\), \(S=(A-1)/(p-1)\), so the positive remainder after subtracting \(m=Aq\) from \(\sigma(m)-2\) is \(S q+A+S-2\). For \(p\ge3\), \(q\ge3\), this is strictly below \(A(q/2+3/2)\le Aq\). For \(q=2,p\ge5\) it is below \(A(1+3/4)<Aq\). For \(p=3,q=2\) it is \((5A-7)/2\); the only possible positive multiple of \(2A\) would force \(A=7\), not a power of 3. For \(p=2\) the remainder is \((A-1)q+2A-3\), strictly between 0 and \(2Aq\) since \(q\ge3\), and hence it must equal \(Aq\). Solving gives the display. In addition \(e\) must be even if \(r\) is prime: if \(e\) is odd, \(X=2^{e+1}=v^2\) and \(r=X^2-3X+1=(v^2+v-1)(v^2-v-1)\) is composite for \(v\ge2\). These are necessary reductions, not sufficiency for prime \(r\) or exact order \(m\). The exponent-two restriction is genuinely additional: \(e=4,q=29,m=464,r=929\) is another prime completion with exact order \(464\), as \(929\) is prime by trial division up to 30 and \(2^{232}\equiv-1,\ 2^{16}\equiv506\bmod929\).

In the inherited convention \(F\) counts interior proper divisors, \(U\) counts prime proper divisors, and \(S_{\rm sf}\) counts squarefree interior proper divisors. After the new prime is appended to a nonsquarefree source, \(N=p^e q r\) for \(e\ge2\) gives
\[
              F-U-S_{\rm sf}=4(e+1)-2-3-7=4(e-2).
\]
There is also a literal, permutation-equivariant reason for balance when \(e=2\). Keep the seven nonempty squarefree readings, and send the three **tagged copies** of prime divisors \(p,q,r\) to the three remaining readings \(p^2,p^2q,p^2r\), respectively. It is equivariant under exchange of the simple primes; there is no need to identify the prime copies with the squarefree copies. For squarefree \(e=1\) the defect is nonzero instead. Thus square completion, clock divisibility and divisor balance together force **\(m=20,r=41,\sigma(m)=42\)**; \(2^{10}\equiv-1\) and \(2^4\equiv16\pmod{41}\), together with \(2^{20}=1\), check the required order 20. Within the other composite balanced family \(p^3\), an analogous prime square-completing multiplier cannot even exist: \(\sigma(p^3)-1=p(p^2+p+1)\). The prime family is degenerate and is not part of this uniqueness statement.

This is the precise sense of a three-leg completion, not a Euclidean Pythagorean identity. One leg closes the divisor sum after tensoring by a new prime, one is the integral clock, and the balance forbids all other exponents. Numerically \(42^2=42+41\cdot42\); it matches diagonal versus off-diagonal cardinalities of the square of a 42-set. Equality of these sizes alone does not align any chosen clock.

## 2. The two 42-site geometries cannot retain the same two projections

The divisor-sum model is the product \(X=\mathbb P^2(\mathbb F_2)\times\mathbb P^1(\mathbb F_5)\) with \(7\cdot6=42\) sites. The Bruhat cells in the two factors give the summands \(1+2+4\) and \(1+5\), so their products are exactly the six divisor weights of 20. On the clock side \(Y=\mathbb P^1(\mathbb F_{41})\), the map \(y\mapsto2y\) has cycle type \((20,20,1,1)\). Any identification of \(X\) with \(Y\) can be tested for which marked product fibers map to whole fibers.

There is no invariant system of equal blocks of sizes \(3,6,7,14\) for this permutation. A block containing a fixed site would be invariant, hence a union of full point-orbits, and if its size is less than 20 it can contain only the two fixed sites. The only proper nontrivial block sizes that survive are 2 and 21, both attained. There are exactly **21** invariant matchings into size-two blocks: the fixed sites must pair, and the long cycles either each pair antipodally or are matched across with one of 20 relative phases. Size 21 has just two partitions: each long cycle gets one of the two fixed sites. The 21 invariant matchings are set-theoretic; none is induced by a commuting fixed-point-free projectivity. The projective centralizer of doubling consists of diagonal maps, since swapping the two fixed anchors conjugates doubling to its distinct inverse. This is a genuine sidecar to the earlier 21- and 42-slot work, not an identification of the Moore strip or the associahedron with a projective line.

**Sharp partial comparison:** in a \(7\times6\) presentation of the clock, at least **five** of the thirteen marked fibers (seven rows and six columns) must be sent to split sets; exactly five are achievable. In either axis, draw an arrow when a fiber is sent to a whole fiber. These arrows form disjoint chains with no cycles: a cycle of intact fibers of length \(L\) forces each constituent point-orbit to have length divisible by \(L\). With \(L\le7\), one has \(L=1,2,4,5\) by the possible point lengths 1 and 20. For \(L=1\), an invariant fiber of size 6 or 7 is impossible. For \(L>1\), the total number of sites \(6L\) or \(7L\) would have to be 20 or 40, impossible. Thus cycles never occur and the number of split fibers is the number of chains. Any fiber containing a fixed point is an isolated node. With at least one isolated node each axis requires at least two chains, since more than one fiber remains. If both achieved exactly two chains, both fixed points would have to be in the unique isolated row and the unique isolated column, impossible since they intersect at just one site. So at least five chains in total are needed.

A witness uses row-major labels \(0,\ldots,41\), six per row, and permutation images
~~~
7 8 9 10 11 6   13 14 15 16 17 12   19 20 21 18 22 23
25 26 27 28 29 24   31 32 33 34 30 35   37 2 39 5 36 0
1 38 3 4 40 41
~~~
The two long cycles start at 0 and 1 and both have length 20; 40 and 41 are fixed. Rows 0 through 4 map to whole rows, and columns 0 through 2 map to whole columns. Both coordinate partitions therefore cannot be preserved in a one-arrow product comparison, but the disruption has an exact finite budget. The inherited 42-vertex associahedron has a different carrier (coherent bracketings), and the archived 42-out-of-49 Moore strip is a partial matching; neither count alone repairs these forced splits.

## 3. A marked integral comparison with a cheap norm, and the price of a genuine return

For a length-\(n\) clock, let \(L_n\) be the augmentation lattice in its integral permutation module (coefficients sum to zero), with the Euclidean metric restricted from the marked site basis. Rotation \(T\) is an isometry in one real frame and acts integrally at every coefficient prime. The **comparison** \(I-T:L_n\to L_n\) has operator norm at most 2, and its cokernel is \(\mathbb Z/n\). Indeed \(L_n=(t-1)\mathbb Z[t]/(t^n-1)\) is isomorphic to \(\mathbb Z[t]/(1+t+\cdots+t^{n-1})\), and quotienting by \(I-T\) amounts to \(t=1\). For the projective 41-clock the two nontrivial orbits yield \(L_{20}\oplus L_{20}\), retaining the two marks and an integral determinant of size \(20^2=400\). The fixed anchors are separate and are not counted in this nonzero determinant. This gives the same kind of finite-place depth readout as a cyclic component lattice, not a construction of the Tate curve or a descended motivic shtuka.

**Sharp finite-order rank barrier.** Suppose an integral lattice \(L\) has a return \(T^n=I\), no rational fixed direction, and \(\operatorname{coker}(I-T)\cong\mathbb Z/n\). Then
\[
             \operatorname{rank} L\ \ge\ \sum_{p^a\parallel n}(p^a-1).
\]
Proof: the rational minimal polynomial is a product of **distinct** \(\Phi_d\), \(d\mid n,d>1\). It also annihilates the integral operator, so \(f(1)\) kills the cokernel; by cyclicity \(n\mid f(1)\). The values \(\Phi_d(1)\) are \(p\) for \(d=p^j\) and 1 otherwise, as follows inductively by evaluating \((t^d-1)/(t-1)\) at 1. For each \(p^a\parallel n\) all \(a\) distinct factors \(\Phi_p,\ldots,\Phi_{p^a}\) must be present. Their degrees sum to \(p^a-1\), giving the bound. It is attained by the orthogonal sum of the augmentation clocks \(L_{p^a}\), since the cokernels have coprime orders, and the total return has period \(n\). In particular at 20 the minimal rank is 7, from 4 and 5, if only a cyclic index and a return need be retained. It is 19 for a chosen regular 20-orbit with its augmentation realization. Using \(\Phi_{20}\) alone would give determinant \(\Phi_{20}(1)=1\): it retains primitive period but loses the entire depth. This is a sharp separation between “exact return” and “integral multiplicity.”

**A different arrow buys logarithmic rank.** Drop the condition that the arrow is \(I\) minus a finite-order return. Write \(n\ge2\) in binary as \(1b_1\cdots b_k\), \(k=\lfloor\log_2 n\rfloor\). Use \(2k\) generators \(y_0,\ldots,y_{k-1},x_1,\ldots,x_k\), set \(x_0=y_0\), and use the \(2k\) relations
\[
      y_i-y_{i-1}=0\ (1\le i<k),\qquad
      x_i-2x_{i-1}-b_i y_{i-1}=0\ (1\le i\le k),\qquad x_k=0.
\]
The integer matrix \(B_n\) of this presentation, or its transpose under the other convention, has maximum absolute row and column sums at most 4, hence real Euclidean operator norm at most 4 in the same marked basis. Integral unit eliminations give \(x_k=n y_0\) and no other relation on \(y_0\). Thus the cokernel is \(\mathbb Z/n\), and the actual nonzero determinant has absolute value \(n\). The order of rank growth is optimal among norm-at-most-four arrows by the determinant bound \(|\det B|\le4^{\mathrm{rank}B}\). At \(n=p^a\), this contrasts logarithmic rank for a bare comparison with the exact \(p^a-1\) rank lower bound for the finite-order version. The construction encodes the bits of a **given** \(n\); it is not a method of deriving unknown degeneration from unrelated Frobenius traces.

The next shtuka-style test is to attach such a marked, controlled comparison to actual elliptic integral lattices, justify descent over the prime charts, and intertwine Frobenius while keeping a bounded real norm on the comparison. The equal-cokernel presentations above are abstractly stably equivalent, but unconstrained Smith operations may cost height and do not intertwine returns. The binary matrix therefore demonstrates exactly which cost can be separated, and the finite-order rank barrier states what cannot be gained by relabelling it a return.
