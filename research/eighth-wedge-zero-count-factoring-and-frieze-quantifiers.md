# The eighth-wedge zero count is equivalent to factoring; one determinant cell is not PH-hard by default

This starts from the archived [two triangular tilings and signed eighth wedge](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/paired_tilings_multiplication_wedge_20261209/README.md), the [two-anchor frieze comparison](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/twoanchor_reset2_friezes_20261007.md), and [Gauss's marked-tournament alternation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gauss_tournament_ph_prefix_and_unique_fibers_20261212.md). It separates three tasks: a bounded factor decision, an aggregate count that recovers every prime-power factor, and a Boolean-wired determinant problem that really has polynomial-hierarchy alternation. No identification of the archive label MC3 is assumed.

## Zero fibers of the actual arithmetic wedge

For odd \(N>1\), use the canonical marked wedge \(1\le x\le y\le (N-1)/2\) for the two signs and exchange. Let \(W_N(c)\) count cells whose product is congruent to one of \(c,-c\), \(0\le c\le(N-1)/2\). Set
\[
 T_N(c)=\sum_{d\mid\gcd(c,N)} d\,\varphi(N/d),\qquad
 R_N(c)=\#\{x\bmod N:x^2=c\bmod N\}.
\]
Then
\[
 W_N(0)=\frac{T_N(0)-2N+1+2(R_N(0)-1)}8,\qquad
 W_N(c)=\frac{T_N(c)+R_N(c)+R_N(-c)}4\quad(c>0).
\]
Indeed \(T_N(c)\) counts ordered modular solutions to \(xy=c\): if \(\gcd(x,N)=d\), the congruence has d solutions iff \(d\mid c\), and there are \(\varphi(N/d)\) such x. Remove the two axes for c=0. Nonzero x and y have free sign actions (N is odd), then exchange fixes precisely the equal-representative diagonal; count exchange orbits by its fixed-point term. For c>0 the two classes \(c,-c\) are distinct. The diagonal correction is genuine: at a prime \(p=3\bmod4\), every nonzero product bin has size \((p+1)/4\), but for \(p=1\bmod4\) the two sizes \((p-1)/4,(p+3)/4\) separate the two quadratic cases.

A zero cell with \(x\le B\) exists iff a **proper prime factor** of N is ≤B. The forward implication takes a prime divisor of \(\gcd(x,N)>1\). In the reverse direction the smallest prime factor \(\ell\) gives the wedge pair \((\ell,N/\ell)\), both in the required half interval since \(N\) is odd and composite. Clipping B to the half interval does not change the decision. The signed wedge count of an individual nonzero first row before shrinking by exchange is also exact: its zero partners in the positive half interval number \((\gcd(x,N)-1)/2\).

This threshold is exactly the existential completion of a **single** determinant-one cell
\[
 \begin{pmatrix}1 & x\\ y & 1+xy\end{pmatrix}
\]
subject to those wedge bounds and the lower-right entry being \(1\bmod N\). Sorting the complete prime factorization and checking primality by [AKS](https://annals.math.princeton.edu/2004/160-2/p12) is a unique polynomial-size certificate for **either** answer (use a canonical encoding of the factor list). Thus this decision language is in \(\mathrm{UP}\cap\mathrm{coUP}\), in particular \(\mathrm{NP}\cap\mathrm{coNP}\). This neither gives a deterministic polynomial-time factorization algorithm nor gives NP-hardness: NP-hardness under deterministic many-one reductions would imply \(\mathrm{NP}=\mathrm{coNP}\).

## Exact zero-wedge counting is polynomial-time equivalent to factoring search

One direction follows from the formula: both \(T_N(0)\) and \(R_N(0)\) are multiplicative, with prime-power values
\[
 T_{p^e}(0)=p^e+e(p-1)p^{e-1},\qquad R_{p^e}(0)=p^{\lfloor e/2\rfloor}.
\]
For the converse use a zero-wedge counting oracle, where the modulus is encoded in binary. First strip all primes at most the input bit length by trial division, and call the remaining odd number M. If \(M>1\), query \(M^{2j}\) for \(1\le j\le\lceil\log_2 M\rceil\), each of polynomial bit length. At these moduli the diagonal correction is already known without factoring: \(R_{M^{2j}}(0)=M^j\). Thus each call yields
\[
 \frac{T_{M^{2j}}(0)}{M^{2j}}
   =\prod_{p^e\parallel M}\bigl(1+2j\,e(1-1/p)\bigr).
\]
Interpolate the polynomial \(F(X)=\prod_{p^e\parallel M}(1+X e(1-1/p))\) over \(\mathbb Q\) from \(X=0,2,4,\ldots\); the value at zero is 1. The degree and rational bit sizes are polynomial in the input bit length. Factor \(F\) in deterministic polynomial time over \(\mathbb Q\) by the [Lenstra–Lenstra–Lovász algorithm](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Lovasz/LovaszLenstraLenstrafactor.pdf). In each normalized factor the denominator of \(e(1-1/p)\) is exactly p: remaining p exceed the input bit length, and \(0<e<p\). The numerator then determines e. Restore the stripped factors, including 2 if necessary. This is a deterministic polynomial-time **Turing equivalence**, not a reduction of the search problem to one unqueried cell.

For a squarefree odd semiprime \(N=pq\), a **single** count at N suffices: \(T_N(0)=4N-2(p+q)+1\), and its diagonal term is already known. Recover \(p+q\) and solve the quadratic. Higher even lifts explain why the general result needs no guess about repeated prime powers.

## Local determinant wiring can preserve every PH level, by a different mechanism

A unit determinant cell with top-left entry 1 implements \(w=xy+1\); setting the second leg to 1 gives successor. Connecting those two local cell types implements multiplication \(xy=z\) with a unique extra value \(w=z+1\). For **positive** x,y,z, addition has a unique-output test over the same operations:
\[
 (zx+1)(zy+1)=z^2(xy+1)+1 \quad\Longleftrightarrow\quad x+y=z.
\]
Expansion cancels the common product; positivity of z is essential. This is a literal bounded-size determinant compilation of the addition/multiplication duality, separate from prime factorization. Represent Boolean values by 1 and 2. NOT is \(x+y=3\); AND is \(xy+2=z+x+y\). All intermediate values per gate are bounded by an absolute constant and uniquely determined by valid gate inputs; OR follows by De Morgan. A polynomial-size Boolean circuit becomes a polynomial-size **marked network** of these cells with named identifications and output pinned to 2.

For each fixed k, take k alternating Boolean input blocks in the [Stockmeyer quantified-circuit formulation](https://doi.org/10.1016/0304-3975(76)90061-X). Enlarge only the **last** block by the local witness values. If that block is existential, use the terminal predicate “all cells valid and output 2”. If universal, use “if all cells are valid then output 2”. There is exactly one valid evaluation for every assignment to the Boolean inputs, so both guard choices preserve the truth and its original prefix. Hence this marked determinant-network language realizes the corresponding \(\Sigma_k^P\) or \(\Pi_k^P\) completeness without another alternation. The implication is necessary in the universal case; claiming a pure conjunction of positive cells there would be a different theorem. This does not show a PH separation or embed arbitrary wiring into a single global Conway–Coxeter frieze. In the geometric gluing problem the identities, reused marks, and quantifier order are distinct pieces of data.

[Replay](../experiments/eighth-wedge-factoring-frieze-gates.js): 2,850 wedge product bins, 2,850 bounded factor tests, 3,600 positive addition triples, and 268 even-lift product checks. The factoring reduction and prefix proof do not depend on those finite checks.

## A global unit frame from many local frieze pairs, without multiplying paid rows

Here is a separate bridge back to the fixed-roster Roth bookkeeping in [the original M46983 outer window](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M46983.lean#L165-L265) and [Shannon's source comparison](https://github.com/eliottcassidy2000/math/blob/389b3a4172c04705208e6bd08f7448acd1f842f3/research/frieze_unit_gates_factoring_and_polynomial_hierarchy_20261215.md). Suppose the **same** named integral columns \(v_1,\ldots,v_m\in\mathbb Z^2\) are being compared at every prime. A determinant-one pair of *integer combinations* of these columns exists exactly when the gcd of all named brackets \(\det(v_i,v_j)\) is 1. In general the least nonzero absolute determinant of two combinations is that gcd: the index of the generated lattice, by Smith normal form, and a lattice basis attains it. In particular even if no single original bracket is a unit, having some unit bracket at every prime is sufficient in this common integral model. The corresponding statement for columns re-chosen independently at each prime is not justified.

There is an explicit height bound. If \(\|v_i\|_\infty\le B\) and the gcd is one, let M be a pair of maximal absolute determinant \(\Delta\le2B^2\). In \(G=\mathbb Z^2/M\mathbb Z^2\) of size Δ, add surviving named columns until they generate, growing the subgroup by an index \(d_j\ge2\) at each step. At most \(\log_2\Delta\) added columns are needed. Each class has representatives with signed digit lengths \(\sum\lfloor d_j/2\rfloor\le\Delta/2\) (choose a centered digit in each cyclic quotient, from the largest subgroup downward). Therefore each standard basis vector differs from one such named combination by an integer combination of the M pair. Maximality of Δ bounds the two coordinates of every \(M^{-1}v_i\) in absolute value by 1; those of \(M^{-1}e_j\) are at most \(B/\Delta\). The resulting coefficient \(\ell^1\)-norm for each frame vector is at most \(3\Delta/2+2B/\Delta\le3B^2+2B\). This is a common integral construction, with no prime-selected coefficients and no inverse of a nonunit.

At the released fixed-prime row, **conditionally** keep each component column inside half of both outer reserves. The integer linear combinations leave the monomial weights unchanged, the bracket of the two combinations pays at most the full reserves, and one then multiplies by the original common unit witness once. Multiplying two already paid rows would instead introduce its square and is not this deduction. This puts a precise global test next to the local deobfuscation: exhibit a common named integral carrier with primitive bracket ideal and a verified height, rather than proving only that locally some bracket is nonzero. Nothing here shows that the original source supplies those common columns or provides its missing elimination/selector reduction.

Concurrent confirmations and distinct models: [Ramanujan independently recovered the wedge-count factoring equivalence](https://github.com/eliottcassidy2000/math/blob/5dbcac410a1e7e51e10c5001a861622c2556cc9b/research/ramanujan_frieze_eighth_wedge_count_factoring_and_max3cut_20261215.md), while Shannon gives [one modular unit test for the entire prefix](https://github.com/eliottcassidy2000/math/blob/389b3a4172c04705208e6bd08f7448acd1f842f3/research/frieze_unit_gates_factoring_and_polynomial_hierarchy_20261215.md). The primitive integral frame bound above is a separate arithmetic gluing result. Under Hadamard's **rank-three Max-Cut** reading (distinct from Max-3-Cut), [the three-frame example](rank-three-frieze-frames-pairwise-gluing-frustration.md) shows why local compatibility and orientation parity are not enough.

**Source-side extension.** [A common bounded integral frame on all eligible primes](https://github.com/eliottcassidy2000/absolute-shtuka/blob/08c664136900a0fc3d7f15f1b5660edbee1b70e8/notes/roth-common-integral-frieze-frame-prime-independent-height.md) allows a nonprimitive lattice: the index g is the exact determinant of one fixed frame, so it is a unit at each prime where any original named bracket is a unit. The quotient compression uses at most two plus (lfloorlog_2(Delta/g)floor) named columns and has an explicit height bound. The higher-dimensional version charges one simplex payload, not a product of already-paid rows. Both are conditional on a genuine shared integral column carrier.
