# An exact marked macro-edge for Collatz: the 147 and 109 mirror

Use the [directed wedge certificate](https://github.com/eliottcassidy2000/math/blob/c06a408589a2af07310e71f62da7bdf94627e23a/research/collatz-directed-wedge-first-descent-cycle-filtration.md) and the [two signed marks of the original eighth wedge](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md). The usual Collatz parity-cylinder property follows from the finite 2-adic conjugacy of [Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), or directly from the odd affine numerator, as below.

## Exact finite repetition on the same marked integer

For a binary shortcut word w of length k with s odd steps, write its affine transfer on sign rail ε as
\[
 F_\epsilon(n)=(3^s n+\epsilon B)/2^k,\quad B\ge0.
\]
The signed branch maps use (3n+ε)/2 at odd sites and n/2 at even sites. Introduce the **marked seam coordinate**
\[
 Q_\epsilon(n)=(2^k-3^s)n-\epsilon B.
\]
A marked integer takes the word w **j consecutive times** if and only if
\[
 2^{kj}\mid Q_\epsilon(n).
\]
On that domain \(Q_\epsilon(F_\epsilon^j(n))=3^{sj}Q_\epsilon(n)/2^{kj}\). In particular, for \(Q_\epsilon(n)\ne0\) the exact number of complete packets available from that same integer is \(\lfloor v_2(Q_\epsilon(n))/k\rfloor\). The signed height read on the same macro-edge is
\[
 n-F_\epsilon^j(n)
 =\frac{(2^{kj}-3^{sj})Q_\epsilon(n)}
         {2^{kj}(2^k-3^s)}.
\]
Both criteria use the same integer mark, with no reselection of a residue lift.

Proof: if the branch formulas are applied formally, the final numerator has odd coefficient in n. It is integral for exactly one residue modulo \(2^k\). Recursive parity lifting supplies exactly one residue that actually takes w, hence these residues agree. The congruence is just \(2^k\mid Q_\epsilon(n)\). The transport of Q then gives the stated iteration criterion by induction since 3 is odd. Any fixed positive integer allowing infinitely many copies therefore has \(Q_\epsilon(n)=0\): it must be the actual rational fixed point of this particular macro-edge. That is an obstruction to repeating one template forever, not to aperiodic Collatz survivors.

## The two consecutive pentagons name 147 and 109

For w=1100, \(k=4,\ s=2,\ B=5\). The macro-edge carries \(Q_\epsilon=7n-5\epsilon\) by the exact factor 9/16. Let \(r_\epsilon(j)\) be the least positive legal seed for j copies. Then
\[
 r_+(j)=\frac{16^j u_j+5}{7},\qquad
 r_-(j)=16^j-r_+(j),\qquad
 (u_1,u_2,u_3,u_4,\ldots)=(1,4,2,1,\ldots).
\]
The numerators follow from \(16\equiv2\bmod7\): the required positive multiplier u cycles with period three. The plus root is 5/7 and the minus root is −5/7; their finite positive representatives are complementary on the 16^j clock. In fact, for any w with an odd step, the two signed minimal seed addresses sum to \(2^{kj}\): the linear congruences are negatives of each other and neither root address can be zero, due to the first odd decision.

| copies | least + seed | least − seed | + landing | − landing |
|---:|---:|---:|---:|---:|
| 1 | 3 | 13 | 2 | 7 |
| 2 | 147 | 109 | 47 | 34 |
| 3 | 1171 | 2925 | 209 | 520 |
| 4 | 9363 | 56173 | 938 | 5623 |

The starts sum to \(16^j\); the landings sum to \(9^j\), because the two affine intercepts cancel. For j=2 the full cylinders, not just the least lifts, are
    +: 147+256q → 83+144q → 47+81q,
    −: 109+256q → 61+144q → 34+81q,
for q≥0. Thus 147 and 109 are actual opposite-side addresses of the same two-pentagon recipe, not a shared numeral coincidence. The two minimal seed sequences obey \(r_\pm(j+3)=4096r_\pm(j)\mp2925\). For these packets, \(v_2(7n-5\epsilon)\) can be read from the faithful wedge mark, and the height sign is automatic for any allowed positive seed. A larger tournament can encode the exact quotient rather than giving the orbit freedom to pick a different marked start.

For an integer height cap \(X\), a nonfixed seed can run at most \(\lfloor(\log_2(|2^k-3^s|X+B))/k\rfloor\) consecutive copies. In the 1100 primitive family the exact minima above are sharp and grow like \(16^j\). This supplies a macro-edge with an exact arithmetic run-length guard. A global Collatz proof would still have to force arbitrary trajectories into descending blocks or rule out infinite switching among the other packets.
