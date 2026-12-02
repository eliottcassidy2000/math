# Growing a directed triangle and preserving genuine signed Collatz parity

Follow-up to [the 63 growth and transitive-port barrier](../chanpak_63_octonion_and_transitive_port_barrier_20261202/README.md) and [the forced Fermat prefix](../fermat_f64_f1_quadratic_collatz_fractals_20261202/README.md). The two calculations distinguish a fixed congruence marker for a tournament count from a growing exact marker for integer parity.

## 1. A cyclic port can recur indefinitely, but the simplest templates miss the 7 ray

Use the directed triangle \(A\to B\to C\to A\). Replace the three vertices by nonempty transitive chains of sizes \(a,b,c\), with uniform contacts between chains. A Hamiltonian path collapses to a cyclic word of maximal runs, and \(f_m(r)=r!S(m,r)\) counts allocations of \(m\) vertices of a chain to \(r\) ordered nonempty runs, each run necessarily in increasing order. Put \(f_m(0)=0\) for \(m>0\). For a rational generating function in the run variables \(X,Y,Z\), its evaluation means replacing each monomial \(X^iY^jZ^k\) with \(f_a(i)f_b(j)f_c(k)\), and summing. The result is finite because \(f_m(r)=0\) for \(r>m\).

Without exterior vertices the relevant run series on words containing all three letters is
\[
 \frac{XYZ(3+X+Y+Z+XY+XZ+YZ)}{1-XYZ}.
\]
In each block of three successive runs the three ports occur once. The three starting points give the coefficient at equal run counts; the one- or two-run surplus has a prescribed starting point.

With one fixed exterior vertex that beats only \(A\) among the three ports, split a spanning run word on that vertex. The left segment is empty or ends at \(B,C\); the right segment is empty or starts at \(A\). The series is
\[
\frac{(1+Z)(1+Y+XY)(1+X+XY)}{(1-XYZ)^2}.
\]
This single case covers every mixed uniform apex via cyclic relabeling or converse; an all-in or all-out apex leaves the bare count unchanged.

**All-order result:** neither template hits \(7\cdot3^j\) for any \(j\ge0\). The proof uses an eight-state phase marker at each port: store size 1 or 2 exactly, and otherwise store size modulo 6. The inclusion-exclusion formula \(f_m(r)=\sum_{i=0}^r(-1)^{r-i}\binom ri i^m\) shows that for \(m\ge3\) this determines \(f_m(r)\bmod504\) for all \(r\). Indeed \(504=8\cdot9\cdot7\); nonunits are killed by exponent 3 at each prime power, and units have exponent dividing 6. Equivalently one can discard run counts at least 7, since \(7!\) is divisible by 504. The possible ray residues are \(7,21,63,189\), with the last two alternating once \(j\ge2\).

The exact representative check is on sizes 1 through 8. For the bare template the only surviving sorted representative is \((2,4,4)\); with the mixed apex the only survivors, up to interchanging \(a,b\), are \((2,4,3)\) and \((4,4,1)\). All three have actual height 6069 and residue 21. The only ray target with residue 21 is 21 itself. Increasing any chain size never decreases the Hamiltonian-path count: each old path extends by inserting the new vertex at some correct slot, and deleting that vertex recovers the old path. Thus no larger representative lift can hit 21. The finite check is a proof for arbitrary lengths, not a bounded-height search. The verifier contains a second direct subset-DP check of the apex count on small boards.

With two fixed exterior vertices \(D\to E\) we tested all \(8^2=64\) contact masks to the three ports. Let \(W(S,F)\) again have denominator \(1-XYZ\); its numerator sums the products of 1, 2 or 3 successive cyclic letters whose first letter lies in \(S\) and whose last lies in \(F\). Include a term 1 in the series if that segment may be empty. A full word with exterior order \(D,E\) is the product of three such series: a prefix ending at an in-neighbor of \(D\), a middle segment going from an out-neighbor of \(D\) to an in-neighbor of \(E\), and a suffix starting at an out-neighbor of \(E\). The middle may be empty exactly for the exterior order in which the two vertices are adjacent in the forward direction. Sum the two orders. This gives an independently specified finite polynomial divided by \((1-XYZ)^3\).

For equal lengths \(a=b=c\), even two exterior vertices leave **no** ray-compatible residue among the eight phase representatives, so equal-length growth in that class is impossible at every size. Unequal lengths are not ruled out: there are 240 mask/phase triples (of 32768) with a possible ray residue, 48 (of 13824) with all lengths at least 3 and residue 63 or 189. The verifier reports these counts; none of the tested exact heights is a new hit (this last finite observation is not used as an obstruction). This suggests unequal ports with at least two exterior vertices, not simply growing the same triangle in lockstep. Another all-order restriction is that any host with a cyclic set of three expanded ports contains the bare template, so with \(m=\min(a,b,c)\) its count is at least \(3(m!)^3\): use \(m\) runs of each letter and choose any of the three starts. Thus for a prescribed ray height \(7\cdot3^j\), \(m=O(j/\log j)\). Growing all three ports linearly in the number of ternary levels cannot work.

## 2. An optimal after-prefix marker for the actual Fermat-index parity word

Use the actual shortcut map on positive integers, \(T(x)=(3x-1)/2\) if \(x\) is odd and \(T(x)=x/2\) if \(x\) is even. No primality of the Fermat number is assumed. Starting at \(2^{2^j}+1\), \(j\ge1\), the previous work gave \(2^j\) odd steps then one even step, reaching \(Y_j=(3^{2^j}+1)/2\). Put
\[
u_j=\frac{3^{2^j}-1}{2^{j+2}},\qquad u_1=1,\qquad
u_{j+1}=u_j+2^{j+1}u_j^2.
\]
The \(u_j\) are odd, so \(Y_j=1+2^{j+1}u_j\). An odd shortcut divides the deviation from the fixed point 1 by 2 and multiplies by 3. Hence there are exactly \(j+1\) further odd steps, then one even step, leaving the actual integer
\[
Z_j=\frac{1+3^{j+1}u_j}{2}.
\]
The complete forced prefix up to this cut is \(1^{2^j}0\,1^{j+1}0\).

For \(k\ge2\) and \(j\ge k\), \(u_j\equiv u_k\bmod2^{k+1}\) by the recurrence. Consequently, to predict the next \(k\) bits after the cut, it is sufficient to carry \(j\bmod 2^{k-1}\): compute \(Z_j\bmod2^k\) from the stabilized unit and \(\operatorname{ord}_{2^{k+1}}(3)=2^{k-1}\). This order is exact by the standard doubling valuation. The next \(k\) bits are in bijection with the initial residue mod \(2^k\), by the [Bernstein–Lagarias parity conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13) or directly: if \(x'\equiv x\bmod2^r\), the next \(r\) bits agree, and the \(r\)-step image difference is \(3^c(x'-x)/2^r\), so changing the next input bit changes the next parity bit. The same proof works for the minus sign.

As \(j\) ranges over its \(2^{k-1}\) classes, these residues and hence parity words are distinct. Moreover \(u_j\equiv5\bmod8\) for \(j\ge2\), so \(Z_j\bmod4\) is either 0 or 3; from either residue the second parity bit is even. Thus **every** \(k\)-bit word with second bit 0, and only those, occurs for infinitely many actual \(j\). A marker with no other information about \(j\) needs at least \(2^{k-1}\) distinguishable values, so \(k-1\) bits is optimal. At the next depth exactly one new bit of \(j\) is required. The inverse is constructive: recover \(Z\bmod2^k\) by lifting one parity bit at a time, then solve \(3^{j+1}\equiv (2Z-1)u_k^{-1}\pmod{2^{k+1}}\) by lifting the exponent. Neither an arbitrary-\(j\) asymptotic expansion nor a prescribed hypothetical word is used to certify these positive integer trajectories.

## 3. The F64 / mod-63 phase is blind to all the free bits

Modulo 9, \(Z_j\equiv 1/2=5\) for every \(j\ge1\). Modulo 7 use
\[
 Z_j\equiv (1+3^{j+1}2^{-j-2}(3^{2^j}-1))/2,
\]
with exponents read modulo the orders 6 for 3 and 3 for 2. This gives the exact six-phase pattern
\[
\begin{array}{c|rrrrrr}
j\bmod6 &1&2&3&4&5&0\\ \hline
Z_j\bmod63&5&5&50&50&41&41 .
\end{array}
\]
Each mod-63 value permits one even and one odd \(j\) class. For any given allowed parity word, its unique \(j\bmod 2^{k-1}\) determines the parity of \(j\). For each prescribed trace value, choose its class with that parity; its mod-3 condition can then be combined by CRT with the dyadic word condition. Therefore every allowed word occurs infinitely often **in each of the three mod-63 phases**. The finite-field phase retains a ternary clock but cannot replace even one of the free dyadic bits. This is the precise contrast with the eight-state tournament marker above: the latter preserves a residue of a count, not a literal orbit word.
