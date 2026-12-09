# Vitali-style selection without losing the addresses

This extends [the actual adjacent-order bands and finite-template obstruction](chanpak_short_fibre_interval_overlap_and_template_rigidity_20261209.md), the [marked scale-nine square-sum tree](square_sum_nine_gluing_20261209/README.md), the [old tripling Ferrers board](zeckendorf_ferrers_ternary_double_carry_20261208/README.md), and the [Vitali shell transport distinction](gauss_vitali_marked_shell_transport_20261208/README.md). Three findings: an exact localization of packing changes, a barrier for one physical arc, and a complete arithmetic difference selector assembled out of four actual square-sum histories. The selector is arithmetic, not a new square-sum gluing or a proof of Chan–Pak.

## 1. A Vitali selector for the safe part of a tournament

Let \(T,T'\) be tournaments on the same named vertex set. Let \(\mathcal D\) consist of the triples cyclic in exactly one board. The [C3-structure theorem of Boussaïri, Ille, Lopez and Thomassé](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf) says that equality of the named cyclic-triangle sets is equivalent to a chain of module reversals, each reversing all arcs inside a subset seen uniformly from outside.

A module reversal induces a bijection on directed cycles preserving *each cycle's support*. Reverse every maximal run inside the module on a cycle that crosses it; all joining arcs retain their orientation because exterior contacts are uniform. Reverse an entirely internal cycle as a whole. This involution preserves lengths and thus also bijects all families of disjoint cycles, preserving all their occupied sets. Its composition along the theorem's reversal chain gives equality of the entire named packing polynomial, not merely of the path count.

In particular for any \(U\) that does not contain a discrepancy triple, the restriction to \(U\) has the same complete named cycle ledger in both boards. Let
\[
P_T(\mathbf z,\mathbf x)=\sum_{\Pi}
  \prod_{C\in\Pi} z_{|C|}\prod_{v\in V(\Pi)} x_v
\]
sum over packs of odd cycles. Then
\[
P_T-P_{T'}\ \in\ (x_ix_jx_k:\{i,j,k\}\in\mathcal D).
\]
Indeed a coefficient at vertex support \(U\) is an observable of its induced tournament. Conversely each discrepant triangle appears exactly at its own support with coefficient \(\pm z_3\), so these triples are exactly the minimal supports of the difference. Pick a maximum disjoint collection of discrepant triples; its union is a finite transversal, and every packing whose support avoids that union balances exactly by a support-preserving bijection. The transversal only localizes the difference; it does not bound the sign or weight of the other packs.

This gives a precise limit to a Vitali-style choice of representatives. **Naming every short triangle kills all room to vary the height**, even if one only meant to keep the small pieces fixed. If the aggregate short count is fixed and height changes, named triangles must move: at least one triangle must leave and another enter. For an interval argument, keep the short *totals by pack type*, choose how to relocate actual short supports, and transport those supports that avoid the discrepancy. Arbitrarily pairing equal counts does not preserve this information.

## 2. Arbitrary free contact rows still cannot move one arc forever

Take two apices \(A,B\) above a transitive spine of length \(t\), with every contact free and fixed while the mutual arc is flipped. Put \(n=t+2\) and \(d=t-2=n-4\). Use bits \(a_i,b_i\) to say whether each apex beats spine vertex \(i\). If a changed cycle through the mutual comparison uses \(r\ge2\) spine vertices, its first and last spine sites are \(j<i\), and the intervening vertices are an increasing sublist. Put
\[
 f(z)=\sum_{j<i}\bigl[(1-a_i)b_j-(1-b_i)a_j\bigr]z^{i-j-1}
     =\sum_{\ell=0}^{d}g_\ell z^\ell,\qquad |g_\ell|\le d-\ell+1 .
\]
The signed change in the number of such cycles is \([X^{r-2}]f(1+X)\). Triangles (\(r=1\)) are checked separately. Every changed cycle contains both apices, so it is in no nontrivial disjoint pack: deleting the two apices leaves a transitive graph. Short profile equality therefore says the low odd coefficients of \(f(1+X)\) are all zero.

**Theorem.** A mutual-apex flip preserving the full short cycle ledger cannot change the height at even orders \(n\ge20\), or at odd orders \(n\ge27\). No condition of constant or repeated contacts is imposed.

For even \(n\), the odd part of \(f(1+X)\) can have only degree \(d-1\); for odd \(n\), only degrees \(d,d-2\). Equivalently \(f(z)-f(2-z)\) is twice a linear combination of the corresponding powers of \(z-1\). If the leading nonzero monomial of \(f\) is of degree \(d-h\), its coefficient has absolute value at least one. Evaluating at \(x=4+h\), the ratio of all lower terms to \(x^{d-h}\) is bounded by
\[
 \sum_{j\ge1}(h+j+1)x^{-j}
   =\frac{h+1}{x-1}+\frac{x}{(x-1)^2}.
\]
For \(h=0,1,2\) this leaves lower bounds \(2/9,3/16,4/25\) respectively for \(|f(x)|/x^{d-h}\). On the other hand Taylor expansion gives the bounds in the next table for \((|f(2-x)|+|f(x)-f(2-x)|)/x^{d-h}\):

| order parity | \(h\) | upper bound |
|---|---:|---|
|even|0| \(4(1/2)^d+\frac{2(d+2)}3(3/4)^d\) |
|even|1| \(\frac{15}4(3/5)^{d-1}+4(4/5)^{d-1}\) |
|odd|0| \(4(1/2)^d+2(1+\binom{d+2}2/9)(3/4)^d\) |
|odd|1| \(\frac{15}4(3/5)^{d-1}+\frac{2d+1}{2}(4/5)^{d-1}\) |
|odd|2| \(\frac{40}9(2/3)^{d-2}+6(5/6)^{d-2}\) |

The Taylor coefficients used are bounded by \(d+2\) in the first row, and, in the third row, by 1 at degree \(d\) and \(\binom{d+2}2\) at degree \(d-2\). If the leading monomial is absent, the corresponding bound shrinks to the one in the next row. The displayed upper bounds decrease beyond \(d=16\) (even) and \(d=23\) (odd), and already contradict the lower bounds at those respective cutoffs. Any still lower leading degree means the possible odd Taylor coefficients vanish automatically. Thus the long contribution cannot change. Short equality fixes the triangles as well.

The thresholds leave a genuine finite window. Here are strong two-apex witnesses, checked both by subset path recurrence and odd-cycle ledger; the masks \(a,b\) are read on the increasing spine, low bit first:

| order | \(a,b\) | \(H(A\to B), H(B\to A)\) | what changes at the apex flip |
|---:|:---:|:---:|:---|
|8|5,17|215,213| one 7-cycle |
|9|21,82|509,507| one 7-cycle, no 9-cycle change |
|11|105,198|4839,4867| thirteen 9-cycles and one 11-cycle |

In particular the actual one-arc order-nine interval \([507,509]\) overlaps the previous order-eight fixed-short band \([505,513]\). It also meets the separately verified order-nine \([509,513]\) band using a different short fiber. This is a finite crossing, not a mechanism for larger orders. The theorem identifies exactly what needs to be relaxed next: a joint edit of several comparisons (or a non-spine architecture), not a longer two-apex tape with its same last arc.

## 3. Square-sum: a persistent two-history hole, a complete four-history difference

Use only the certified F-to-F rows of the scale-nine tree from its even seed \(54/55\). The index evolves by \(n'=9n+d'\). Subtract the all-8 spine \(n^0_k=55\cdot9^k-1\), an even index. The displacement \(x\) starts at zero and evolves by
\[
 x'=9x+(-1)^x a,\qquad a\in\{0,1,2,4\}.
\]
This describes actual surviving profiles, not digits in the larger reset code.

**Two histories at the same depth never differ by 46.** In the last step a difference 46 can only come from parent difference 5 with digit difference 1, or parent difference 6 with digit difference \(-8\). Parent difference 6 has equal parities and the digit difference has absolute value at most 4. For parent difference 5, obtaining \(+1\) requires the first parent even and the second odd. But a difference 5 can only come from difference 1 with digit difference \(-4\) (difference 0 cannot give 5). That requires the first input odd and second even, and the only unsigned contact pairs summing to 4 are \((0,4),(2,2),(4,0)\); neither parity changes. So a difference 5 never has the needed even/odd order. The initial depths cause no exception. Also \(46\cdot9^j\) is missing for every \(j\): a difference divisible by 9 requires digit difference zero, so can be divided by 9 and read one level back. This is a recurring obstruction, not a finite chaotic prefix. At depth three a short direct enumeration of the \(4^3\) words gives all differences \(0,\ldots,45\); prepending zero moves preserves them at all later depths.

**Four histories remove the difference holes on the entire balanced window.** Use only the even-preserving three digits \(a=0,2,4\). Then \(x/2\) has literal base-nine digits \(0,1,2\). Group four histories into two positive and two negative rows. At each column
\[
 \{0,1,2\}+\{0,1,2\}-\{0,1,2\}-\{0,1,2\}
 =\{-4,-3,\ldots,4\}.
\]
The columns are independent and no carry is needed in the balanced radix. Thus every even integer from \(-(9^k-1)\) to \(9^k-1\) is a two-plus-two contrast of four **actual** F-addresses of the same depth. Equivalently sums of four normalized even histories cover \(0,\ldots,9^k-1\). In this even-only construction four is minimal: with three rows of any fixed signs, the last normalized digit has at most seven consecutive values, hence cannot cover nine residues. A canonical representative is obtained by giving each positive digit first to its positive first row up to 2, then to the other positive row, and doing the dual for negatives.

This is the precise Ferrers/Zeckendorf parallel: columns and a legality rule are real, but the digits are balanced base nine, not Fibonacci digits. The field-with-one-element reading forgets values while retaining finite sets of marked witnesses; the signed contrast is in the group completion of those counts, not a negative path and not a literal field. The physical square-sum step still missing is a sewing operation that reads the contrast as **one** new index and retains the needed endpoints and parity. The analogous Chan–Pak step needs to read contrasts of several compatible packing ledgers as one actual absolute height. Local cover or choice alone cannot make the subtraction physical.

The constructive next target is to widen *joint-contact* fibers with rearranged named triangles, using the safe-support bijections to cancel the unaffected region. The one-arc theorem and the two-history missing difference give concrete tests that distinguish finite warm-up noise from arithmetic obstructions that reappear at large scales.
