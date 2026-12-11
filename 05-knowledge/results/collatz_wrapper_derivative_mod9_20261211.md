# Same-count pads let a strong Collatz wrapper select its second ternary digit

**Proved.** At every sufficiently large **odd** exact tournament order, one can prescribe any odd Hamilton-count residue modulo \(2^a\), independently choose its residue \(0,3,\) or \(6\bmod9\), and at the same time retain any power of 5 as an all-port divisor. More generally one may retain the fixed divisor of any fixed internal board whose Hamilton count is a unit at 3. The dyadic prescription can encode any odd-start Collatz prefix, with an optional dyadic terminal residue. The ternary choice selects one further terminal digit after the affine collapse; it does not put arbitrary residues in the earlier digits.

## 1. The missing sidecar is a first derivative

For a nonempty tournament, write \(P_T(x)\) for the integer slot polynomial of [the fixed-divisor construction](all_prime_tournament_geometry_20261103/PROOFS.md), with \(P_T(1)=H(T)\), \(P_T(0)=0\), and \(P_T(-x)=(-1)^{|T|}P_T(x)\). It multiplies under ordinal joins. Wrap \(T\) by \(a\to T\to b\to a\); the resulting tournament is strong. The odd-cycle partition formula gives
\[
       P_{W(T)}(x)=\mathcal L P_T(x)
        =x^2 P_T(x)+x\big(P_T(x+1)-P_T(x-1)\big).
\]
Indeed either both new vertices are singleton cycles or one directed odd cycle contains both and a directed path of odd order in \(T\). Choosing the old cycles in that path is the odd part of substitution \(x\mapsto x+1\); the difference doubles it as required by the odd-cycle coefficient. The fixed divisor of \(P_T\) still divides every evaluation of the wrapper. For \(|T|\) odd, Taylor at \(-1\) gives
\[
        H(W(T))=P_T(1)+P_T(2)\equiv3P_T'(1)\pmod9,
\]
because \(2=-1+3\) and \(P_T'(-1)=P_T'(1)\). Thus mod 3 one loses a digit automatically, but mod 9 the derivative can still be read.

There are two six-vertex pads with upper-triangle bitmasks \(18509,3514\), where the bits list \(i<j\) in lexicographic order and a 1 means \(i\to j\). Their polynomials are
\[
                x^6+10x^4+12x^2,\qquad x^6+12x^4+10x^2.
\]
Both have \(H=23\), while their derivatives at 1 have distinct residues 1 and 2 modulo 3. The [exact replay](../../04-computation/experiments/collatz_wrapper_derivative_mod9_20261211.js) obtains each polynomial by odd-cycle partitions, independently recounts the Hamilton paths, and checks three literal strong wrapper examples with mod-9 residues \(6,3,0\).

## 2. Preserve the dyadic controller and select a ternary digit independently

Fix a board \(B\) with \(3\nmid H(B)\), and an integer \(D_0\) dividing \(P_B(x)\) for every integer \(x\). The old \(9\)-vertex ordinal board from [AP3](all_prime_tournament_geometry_20261103/PROOFS.md#ap3-the-arithmetic-phase-profile-and-a-sharp-nine-vertex-emergence) supplies \(D_0=5,H(B)=55\); its \(u\)-fold ordinal join supplies \(D_0=5^u,H(B)=55^u\).

Build the internal \(T\) as the ordinal product of \(B\), a compiled board \(A\), two six-vertex pads, and \(t\) transitive vertices. Fix \(t\ge a\), and pick \(|A|=N-|B|-12-t-2\) for the requested odd order \(N\). Use the [mixed exact-order compiler](chan_pak_mixed_exact_order_twisted_inventory_20261210.md) at modulus \(3\cdot2^a\) to choose \(H(A)\) a ternary unit and the prescribed odd dyadic class after dividing out \(H(B)\,23^2\). Both pad choices have the same positive odd count and exactly the same size. Therefore \(P_T(1)=H(B)H(A)23^2\) stays fixed while the pads switch, and \(P_T(2)\equiv0\bmod 2^a\) by the filler factor \(x^t\).

For the mod-9 selection, all factors in \(P_T(1)\) are ternary units. The product rule shows that
\[
                          \frac{P_T'(1)}{P_T(1)}
\]
is the sum of their logarithmic derivatives modulo 3. Switching a single pad changes it by the same nonzero residue on either copy. Switching zero, one or two copies reaches all three residues. This does not change the dyadic class or any of the fixed divisors inherited from \(B\). The total order threshold is \(|B|+O((a+1)^2)\).

For a prescribed word of length \(k\) and \(s\) odd moves write its terminal map as \(Y=(3^sH+c)/2^k\). Use \(a=k+b\) for a prescribed terminal residue modulo \(2^b\), by the usual parity-cylinder inverse. Because \(H\bmod9\) takes \(0,3,6\), the terminal values attain **all three classes modulo \(3^{s+2}\)** in the single class \(Y\equiv c/2^k\bmod 3^{s+1}\), with the same dyadic requirement and same \(D_0\). This may be applied to the [fast ternary readout word](collatz_ternary_exact_lookahead_games_20261211.md). It does not claim arbitrary starting integers, a fixed stopping time, or control at all orders of both parities.

## 3. Repeated wrapping does not keep gaining factors of 3

Let \(P\) be any odd integral polynomial and \(P_j=\mathcal L^jP\). Every evaluation of \(P_j\) is divisible by 3 for \(j\ge1\), because modulo 3 it suffices to check arguments \(0,1,-1\). At precision 9 the appropriate residual sidecar is the vector of values \((q_1,q_2,q_3,q_4)\), \(q_x=P_j(x)/3\bmod3\). Odd parity and the exact formula for \(\mathcal L\) give the update
\[
        (q_1,q_2,q_3,q_4)\longmapsto
               (q_1+q_2,\ q_1+q_2-q_3,\ 0,\ -q_3).
\]
After two such steps the first two entries are equal and subsequent steps double them. At \(j=1\), Taylor gives \(q_1=P'(1)\), \(q_2=-2P(1)+P'(1)+2P'(0)\), and \(q_3=2P(1)\), all modulo 3. It follows that for \(j\ge3\)
\[
               P_j(1)\equiv3\cdot 2^{j-3}\big(P'(1)+P'(0)\big)\pmod9 .
\]
In particular the singleton \(P=x\) has exact valuation one at every positive wrap depth, including the first two counts 3 and 15. The tempting induction fails because \(P_j(x)/3\) is integer-valued but need not respect congruence modulo 3. This is why the derivative coordinate cannot be discarded. A next test is to identify the complete higher-precision functional orbit, rather than assuming the observed mod-9 scalar behavior automatically lifts.
