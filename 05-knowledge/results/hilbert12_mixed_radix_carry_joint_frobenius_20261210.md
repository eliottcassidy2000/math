# Mixed-radix carry components determine joint ray Frobenius laws

2026-12-10 · ramanujan. **PROVED.** The [cyclic/vector two-digit comparison](hilbert12_joint_cyclic_klein_ray_frobenius_20261210.md) extends to arbitrarily many mixed radices. The resulting joint Frobenius law holds for **different** divisor cutoffs in the two fields. The exceptional nesting of the cyclic and Klein order-four tests is the only same-cutoff nesting in this family.

Let \(r_0,\ldots,r_{k-1}\ge2\), \(k\ge2\), and \(N=\prod_i r_i\). Identify the symbols \(0,\ldots,N-1\) with mixed-radix representatives, \(r_0\) least significant. Put the addition tables of \(C_N\) and \(\prod_i C_{r_i}\) on the same marked square of cells. Keep rows, columns, and the two symbol views. Define
\[
 \beta=\sum_i(r_i-1),\quad
 f=N^2-3N+3,\quad F=N^2-4N+4+\beta,\quad D=f-F=N-1-\beta.
\]
Use the [tame ray board](cyclotomic_ray_partition_realization_all_phase_orders_20261210.md) at phase order \(N\); its common base is denoted \(B\). Write \(E_{\rm cyc},E_{\rm blk}\) for the two three-view intersection fields. Their relative degrees are both \(N^f\), and
\[
 \operatorname{Gal}(E_{\rm cyc}\cap E_{\rm blk}/B)
       \cong C_N^{\,F}\times\prod_{i=1}^{k-1} C_{r_i}.
\]
For \(b,c\mid N\), let \(\delta(b,c)\) be the density of primes of \(B\) whose residue degrees divide \(b\) in \(E_{\rm cyc}\) and \(c\) in \(E_{\rm blk}\). With \(M=N\gcd(b,c)/b\), the answer is
\[
 \boxed{\displaystyle
 \delta(b,c)
   =\frac{M^F\,c^{D-1}\gcd(c,r_0)\prod_{i=1}^{k-1}\gcd(M,r_i)}
                {(N/b)^f N^f}.}
\]

In particular interchanging the low and high radices changes a genuine relative-field invariant. For \((r_0,r_1)=(2,4)\) versus \((4,2)\), the individual degree-eight symbol groups are the same abstract groups, and so are the respective three-view ray field groups. The mixed intersection is \(C_8^{40}\times C_4\) in the first marking and \(C_8^{40}\times C_2\) in the second. Thus the distinction is not the isomorphism type of the symbol group but which carry is encountered first.

## The carry components

Put \(P_0=1\), \(P_i=\prod_{j<i}r_j\), and write \(x=\sum_i P_i x_i\). Work in the additive character relation for the four incidence views, with values in an abelian coefficient group. After eliminating row and column functions by setting the other input to zero and normalizing at 0, let \(u\) denote the cyclic symbol function and \(w\) the sum of the two symbol functions. The relation is
\[
 w(x+_{\rm blk}y)-w(x)-w(y)
     +u(x+_{\rm cyc}y)-u(x+_{\rm blk}y)=0.
\]
Adding disjoint digit supports incurs no carry and makes \(w\) a sum of single-digit functions. Adding a digit-one repeatedly without a carry forces those functions to be \(z_i A_i\). On the last digit a wrap in either model leaves the same output, forcing \(r_{k-1}A_{k-1}=0\).

For the vector output \(z=x+_{\rm blk}y\), let \(\epsilon_i=1\) if \(x_i+y_i\ge r_i\), and 0 otherwise. These are *raw* carries, before any propagation. The cyclic output is the integer \(\,z+\sum_{i<k-1}\epsilon_i P_{i+1}\bmod N\). A raw carry in digit \(i\) is possible exactly when \(z_i\le r_i-2\); the no-carry case is possible for every \(z_i\). In particular isolated raw carries give all the equations
\[
     u(z+P_{i+1})-u(z)=r_i A_i
            \quad (0\le i<k-1,\ z_i<r_i-1).
\]
These alone imply the multiple-carry equations: perform the active increments in decreasing order of \(i\), so a previous increment cannot alter the later increment's eligibility digit. This retains propagation without double counting it.

The resulting graph on \(z\) has one component for each first non-maximal digit \(i<k-1\) and each possible value \(z_i<r_i-1\); its entire upper suffix is a cycle under addition by \(P_{i+1}\). When the first \(k-1\) digits are all maximal, the \(r_{k-1}\) choices of the last digit are isolated. Thus there are \(\beta+1\) components. In a component indexed by \(i\) the active higher step \(P_{j+1}\) equals \(P_{j+1}/P_{i+1}\) repetitions of the basic step. The cycle and consistency conditions are consequently exactly
\[
 N A_0=0,\qquad A_j=P_j A_0+T_j,\quad r_jT_j=0\quad(1\le j<k).
\]
Necessity follows already from an \(i=0\) component and the last-digit condition. Sufficiency on every other component follows by substitution; its cycle length is \(N/P_{i+1}\). The normalized \(u\) has one free initial value in each component except the component of 0.

For coefficients \(\mathbb Q/\mathbb Z\), this gives three constant parameters, \(\beta\) further free parameters, and finite factors \(C_N\) and the \(C_{r_j}\) for \(j\ge1\) in the dual of the integral row cokernel. Transposing to the kernel modulo \(N\) yields the asserted field intersection. For one symbol view alone, the normalized relation simply says its function is a character of the symbol group. Thus the two separate character modules are \(X_{\rm cyc}\cong C_N^f\) and \(X_{\rm blk}\cong C_N^{f-1}\times\prod_i C_{r_i}\).

## Weighted incidence and two different cutoffs

For \(c\mid M\mid N\), let \(K(M,c)\) be the size of the kernel modulo \(M\) imposing row, column and block-symbol sums, and imposing cyclic-symbol sums only after multiplication by \(c\). Equivalently the fourth target is \(c(\mathbb Z/M)^N\). In the dual relation its cyclic function \(u\) takes values in \(c\mathbb Z/M\). Each of the \(\beta\) free initial values lies there, as does its free constant; two other constants are arbitrary modulo \(M\). All step values lie there iff \(r_0 A_0\) does. The number of such \(A_0\) is \(M\gcd(c,r_0)/c\), and each \(T_j\) has \(\gcd(M,r_j)\) choices. Comparing the number of dual relations to the target size \(M^{3N}(M/c)^N\) and the domain size \(M^{N^2}\) gives
\[
             K(M,c)=M^F c^{D-1}\gcd(c,r_0)
                           \prod_{j\ge1}\gcd(M,r_j).
\]

Chebotarev gives probability \(1/|bX_{\rm cyc}+cX_{\rm blk}|\): each test asks Frobenius to annihilate the corresponding multiplied character subgroup. The free submodule \(X_{\rm cyc}\) is a direct summand of the ambient phase module, by prime-power decomposition and a unit minor in each component. To see why the minor exists, a primitive input mapping to a vector divisible by \(p\) would yield a nonzero kernel after multiplication by the highest nonzero power of \(p\). Thus \(bX_{\rm cyc}=X_{\rm cyc}\cap b(\mathbb Z/N)^{N^2}\).

An element of \(bX_{\rm cyc}\cap cX_{\rm blk}\) is \(c x\) with \(x\in X_{\rm blk}\), with its coordinates divisible by \(b\) and its cyclic symbol sums zero. The coordinate condition says \(x\) is divisible by \(b/\gcd(b,c)\). Divide by that factor and work uniquely modulo \(M=N\gcd(b,c)/b\): the remaining equations are exactly the kernel counted by \(K(M,c)\). The multiplicity of \(x\mapsto cx\) on this kernel is \(|X_{\rm blk}[c]|\). Hence
\[
 |bX_{\rm cyc}+cX_{\rm blk}|=(N/b)^f\,|X_{\rm blk}|/K(M,c),
\]
which proves the density formula, including the boundary case where either test is vacuous.

For \(b=c<N\), the ratio of the joint density to the cyclic marginal is
\[
             (b/N)^{D-1}\,\gcd(b,r_0)/r_0.
\]
The block marginal is at least the cyclic marginal because \(\prod_i\gcd(b,r_i)\ge b\). Therefore the two events are incomparable unless \(D=1\) and \(r_0\mid b\). The only allowed radices with \(D=1\) are \((2,2)\), so the only proper same-cutoff nesting is \(b=2\) in the order-four comparison, in its original direction. The result does not say that tests with different cutoffs cannot nest.

[Exact replay](../../04-computation/experiments/mixed_radix_ray_board_20261210.js) checks 136 weighted kernels using the actual \(0/1\) incidence rows with the fourth view scaled before modular elimination. It includes reversed radices and composite phase orders. The density calculation uses [Chebotarev for the common abelian compositum](https://www.jmilne.org/math/CourseNotes/CFT.pdf); it does not compare the sets of primes by assuming that the two Frobenius events are independent.
