# A carry invariant built by counting binary choices

**PROVED reduction.** There is a single formula for a binary invariant at every Fermat index \(n\ge5\). Its definition uses squaring, near-doubling Collatz steps, rotations, and the parity of a binary digit count. It uses neither a factor of the candidate nor the length or labels of its cycles. It detects the [odd marked cycle](fermat-marked-cycles.md) at **every composite**, including ones where the odd pair has moved away from the root. On a prime it is constant. Proving its marked bit is one for all \(n\ge33\) is **OPEN**. The formula is far too large for unstructured enumeration.

## The counter and the invariant

Use \(k=2^n,\ P=2^k+1,\ J=1+2^{k/2},\ g=3/4\bmod P\).
Write \(U\) for the units and \(H=\langle2\rangle\). For depth \(l\ge0\) count
\[
 C_l(y)=\#\{(x,a,b):1\le x<P,\ 0\le a<2k,\ 0\le b<2^l,\
                     2^a g^b x^{2^l}=y\bmod P\}.
\]
All starts are used, even nonunits. For a nonnegative integer \(v\) put
\(\tau(v)=\operatorname{popcount}(v)\bmod2\), including \(\tau(0)=0\).
With \(u_j=1+2^j\), define
\[
 \boxed{Y_l(r)=\bigoplus_{j=2}^{k-2}\tau(C_l(r/u_j)).}             \tag{1}
\]
Each divisor \(u_j\) is an explicit unit by the [marked class calculation](fermat-marked-cycles.md#states-one-step-and-the-two-sets-of-marks). Equivalently multiply the left side in the counter by \(u_j\) and count arrivals at \(r\).

Multiplying \(y\) by 2 cycles \(a\), while multiplying it by \(g\) advances \(b\). On wrapping \(b\), replace \(x\) by \(gx\), a permutation of all starts. Thus \(Y_l(2r)=Y_l(3r)=Y_l(r)\), including at nonunits. Read either lift \(r\) of an odd cyclic word \(E\) as in the [original carry representation](fermat-rule90-tripling.md). The signs differ by a rotation on residues. Consequently (1) gives the actual invariant
\[
     Y_l(E)=Y_l\big(E+S(1+S)q(E)\big),\qquad
                        q_i=E_i(1-q_{i+1}).
\]
Here \(S\) is the forward shift of the original representation. This claim includes the carries.

The counts have a finite recursive implementation over ordinary integers. Start with one chip at each nonzero residue. At round \(i\), starting with \(i=0\), move all chips from \(z\) to \(z^2\), adding at collisions. Duplicate the resulting array by also sending a copy from each occupied \(w\) to \(gw\). After \(l\) rounds the accumulated power of \(g\) has been updated by \(b\mapsto2b+\epsilon\) at each round. These are precisely the \(2^l\) choices in the counter. Sum the final \(2k\) rotations. Zero, if reached, can be discarded since it never leaves zero. For fixed \(b\), the Collatz factor is realized on \(r=z-1\) by taking \(b\) odd steps from \(z=1+4^B x^{2^l}\), \(B>b\). The factor \(4^B\) is absorbed by rotation. Odd representatives of the starting labels can be taken on the [consecutive-parameter Pythagorean spine](fermat-spine-twins.md#the-tree-isomorphism-and-the-squaring-operation), where odd-leg squaring gives the powering step.

## Why the Nim read works, and why a final XOR alone fails

On units put
\[
 B_l=\langle 2,3\rangle U^{2^l},\qquad V_l=U/B_l.
\]
The nonzero values of \(C_l\) on units are all **the same power of two**. Indeed for a unit target only unit starts can contribute. Modulo \(U^{2^l}\) the parameters \(a,b\) give a homomorphism from \(C_{2k}\times C_{2^l}\) onto the image of \(B_l\). Its nonempty fibers have the same dyadic size. Every lift then contributes \(|U[2^l]|\) starts, another power of two, where the brackets denote the kernel of powering. In fact
\[
 C_l(y)=2k\,2^l\,|V_l|\,[y\in B_l]\quad (y\in U).             \tag{2}
\]
This also follows by counting the triples and dividing by \(|B_l|\).
So simply reducing counts modulo two would erase the whole result. The Nim sum of the **digits of each count** is its support indicator. Equivalently the individual digits are \(\binom{C_l(y)}{2^i}\bmod2\) by the binary Pascal identity. The order of the two operations in (1) is important.

Consequently \(Y_l\) on \(V_l\) is the parity histogram of the original marks. Write \(D=[J]\in V_l\) and \(y_v\) for the histogram bit at \(v\). Its exact pairing with the combined marks is
\[
 \begin{aligned}
 M_l&=\bigoplus_{j=2}^{k-2}\big(Y_l(u_j)+Y_l(Ju_j)\big)\\
    &=\sum_{v\in V_l} y_v(y_v+y_{Dv})
     =1+\tau(C_l(J)).
 \end{aligned}                                                \tag{3}
\]
Indeed \(D^2=1\) and \(\sum y_v=k-3=1\bmod2\). If \(D\ne1\) the cross terms cancel in pairs. If \(D=1\) every summand vanishes. This proof uses the quotient by rotations exactly once. Counting each rotation again in (3) would give zero.

This is also a rank law. All multiplicative translates of \(y\) form a basis of binary functions on \(V_l\). In the group algebra its \(2^l\)-th power is the identity since every element has order dividing \(2^l\) and the mass is odd. Thus the translates of \(y+Dy\) have rank zero before separation and \(|V_l|/2\) afterwards. In the second case their span is all functions constant on the \(D\)-pairs. The same argument applies to every odd multiset of unit marks. It is not necessary to pick a winning pair in advance.

## Exactly when the first one appears

If \(P\) is prime then 3 generates \(U\) by its Jacobi sign and the power-of-two group order. All \(M_l=0\) and \(Y_l=1\). Otherwise put
\[
   h=\min_{p\mid P}v_2(p-1),\quad s=h-n-2,\quad d=s+1 .
\]
Then for **every** \(l\ge0\)
\[
                     M_l=[l\ge d].                             \tag{4}
\]
For \(l\le s\) the element \(J\), of order \(4k\) at each prime power, is already a \(2^l\)-th power. At \(l=d\) it survives the further quotient by 2 and 3 by the [multiplicative degree theorem](fermat-multiplicative-degree.md#the-intrinsic-quotient-and-the-local-orientations). The point of that proof is that the minimum-depth components have even total multiplicity, whereas 3 has odd Jacobi parity. Thus removing the tripling direction cannot remove the new \(J\)-direction. Since the \(B_l\) decrease, the bit remains one.

The [strict quarter-depth bound](heraclitus_fermat_deep_2adic_factors_classical_cutoff_20261215.md) gives a universal choice
\[
       l_* = k/4-n-2,\qquad
       \boxed{\ M_{l_*}=1\iff P\text{ composite}.\ }            \tag{5}
\]
This defines the requested invariant candidate independently of a factorization. It does not establish the right side at untested rungs. Indeed (2)–(5) show the precise missing assertion is that **no arrival at \(J\)** occurs in this counter at depth \(l_*\). In this range it is equivalent to nonexistence of a \(2^{l_*}\)-th root of \(J\) modulo \(P\). At a prime such a root exists by cyclicity, and at a composite it would contradict \(J\notin B_{l_*}\).

The [incoming trace cuts](heraclitus-fermat-depth-twenty-four-through-forty-synchronized-cutoff.md) apply if the first one is very late. For example, at \(n\ge33\) and \(d=l_*-t\) with \(0\le t\le9\), take a prime \(p\) attaining the minimum. Its depth is \(h=k/4-1-t\). The complementary pair \(p,P/p\) has the same depth at both entries and lies in trace layer \(k-4h=4+4t\). Thus its trace \((p+P/p-2)/2^{2h}\) must exceed \(10^8\), using also the [first two](heraclitus-fermat-first-two-depth-layers-trace-hundred-million.md) and [next three](heraclitus-fermat-depth-twelve-sixteen-twenty-hundred-million.md) cutoffs. This restricts delayed separation conditional on such a pair. It cannot establish existence of the pair.

## Two degrees of this particular invariant

On a composite at the first separation let \(r\) be the number of distinct prime divisors of \(P\). The quotient is \((\mathbb Z/2^d)^{r-1}\). In the [Nim basis](fermat-multiplicative-degree.md#the-nim-basis) the coefficient of the sole top monomial is the total parity of the function, since \(\sum_{x=0}^{2^d-1}\binom{x}{a}=\binom{2^d}{a+1}\). It is therefore one for (1). Its exact multiplicative difference degree on units is
\[
                         (r-1)(2^d-1).
\]
The minimum possible is \(2^{d-1}\). The gap is the cost of using the entire parity histogram without selecting a coordinate.

In the original \(k\) bits of \(r-1\) for a residue \(r\), every successful \(Y_l\) is nonconstant, so its **spatial algebraic degree** is at least the [tensor bound](fermat-carry-invariants.md#sparse-times-for-every-nonconstant-boolean-observable), at least 20 at \(n=33\) and growing at least as \(k^{\log_{16}(4/3)}\). The multiplicative degree above measures a different variable. At \(F_5\), for example, the histogram on the first quotient is \((12,17)\) before taking parity. On \(F_8\) it is \((76,57,65,55)\) in the orientation of the degree theorem. The quadratic quotient alone gives zero pairing there.

## One round already detects something weaker than an odd marked cycle

**PROVED.** At every composite, \(Y_1\) is nonconstant even on the units. Indeed \(P\) has at least two distinct prime factors. A nontrivial odd exponent in a power representation would give a nontrivial odd factor in \(P-1\) by the geometric sum, and \(P\) lies strictly between squares. Thus \(U/U^2\) has size \(2^r\) with \(r\ge2\). Since 2 is a square and 3 has Jacobi sign \(-1\), \(|V_1|=2^{r-1}\). A parity histogram of odd mass on a set of even cardinality cannot be constant. By contrast all the prime histograms are constant.

This gives an equivalent target for the **original** temporal deficiency even without the marked pairing. At \(l=1\), \(\tau(C_1(y))\) on a unit tests whether \(y\) is a square or three times a square. At a composite at least half the units miss both sets. Proving that some unit misses both for every \(n\ge33\) would suffice. When \(d>1\) the first histogram is nonconstant but its \(J\)-difference still vanishes everywhere on the units. The two phenomena first separate at \(F_8\) in the table of tested cases.

More generally reduction \(V_{l+1}\to V_l\) folds the finer histogram to the coarser one by XOR over each fiber. This is the same operation used for the [dyadic Rule 30 phase sums](fermat-rule30-stationary-dyadic-phase-comb-rank.md), now on multiplicative classes. It preserves the mass but can forget which of two partners was present. One cannot deduce a nonzero marked pairing from the mass alone.

## Reproduction

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_nim_counter.py`. The [checker](../04-computation/experiments/fermat_nim_counter.py) runs the integer chip recurrence on all residues of \(F_3,F_4\) at levels 0 through 3. At indices 5 through 9 it runs the same arrival condition on every unit class modulo \(2^l\)-th powers using the certified factorizations, for \(0\le l\le3\). This second computation uses the factors only to compress the counter. In index order the four-bit rows are \(0111,0111,0111,0011,0111\). At \(F_8\) the checker also verifies the nonconstant histogram before separation.
