# Aliquot sums meet square-sum edge births at 20 and 30

November 30, 2026. This extends the [aliquot overlap theorem](../aliquot_divisor_overlap_20261028/THEORY.md), the [source-tagged 20 and 22 fibres](../session141_metric_aliquot_square_paths_20261102/aliquot_twenty/PROOFS.md), and the [25/32 Fano cut bridge](../square_sum_25_32_fano_cut_bridge_20261130/README.md).

## 1. The same integer counts two different things

Let \(s(n)=\sigma(n)-n\) and let \(e_n=|E(Q_n)|\), where \(Q_n\) is the square-sum graph on \([1,n]\). At 20 we have the two readings
\[
 e_{20}=e_{19}+1+1=20+1+1=22=1+2+4+5+10=s(20).
\]
The two new edges are \(5{-}20\) and \(16{-}20\). The old aliquot theorem already explains \(20+1+1\) arithmetically: \(s(20)=20+2=1+1+20\) is the unit-factor compression, **not** a second proper-divisor list. Moreover 20 is the only integer with five proper divisors and this compression. Here \(20+1+1\) also counts actual graph births.

**The complete intersection is**
\[
 \{n:e_n=s(n)\}=\{1,3,20,30\}.
\]
The only composite sources are 20 and 30. The second is
\[
 e_{30}=e_{29}+1+1=40+2=42
 =1+2+3+5+6+10+15=s(30)=\sigma(20).
\]
At 30 the fresh neighbors are 6 and 19; the old edge \(6{-}19\) closes the unique triangle of \(Q_{32}\). At 20 the two new edges give a new cycle-signature dimension, specifically the direction \(3456\) in the old root-color notation: the simple circuit \(5,11,14,2,7,9,16,20,5\) witnesses it. So 20 is where the parity span first has eight states, and 30 is where the graph first falls outside the triangle-free cut theorem. The two births have quite different effects. In particular \(W_{30}=W_{29}\): the triangle changes geometry without adding a new parity state.

**Proof of completeness.** A new vertex \(n\) gets one earlier neighbor \(k^2-n\) for each \(n<k^2<2n\). Thus \(e_n-e_{n-1}=\lfloor\sqrt{2n-1}\rfloor-\lfloor\sqrt n\rfloor\). The integer replay compares this graph recursion to a divisor sieve through 4095, with a second edge count via the rail formula. To exclude every larger integer, set \(k=\lfloor\sqrt{n+1}\rfloor\). The rails of square sum at most \(n+1\) are entirely within the graph; the \(j^2\)-rail has \(\lfloor(j^2-1)/2\rfloor\) edges. Therefore
\[
 e_n\ge \tfrac12\sum_{j=1}^k j^2-k
       \ge k^3/6-k\ge k^3/7\qquad(k\ge7).
\]
For \(n\ge4096\), \(k\ge(63/64)\sqrt n\), so \(e_n/n\ge (63/64)^3\sqrt n/7\). At 4096 this is greater than \(8.4>\log 4096\) (use \(\log2<0.7\)). Since \((\log n)/\sqrt n\) decreases in this range, \(e_n>n\log n\) throughout. But
\[
 s(n)=n\sum_{\substack{d\mid n\\d>1}}\frac1d
 \le n\sum_{d=2}^n\frac1d<n\log n
\]
for \(n>1\). This proves the all-order cutoff.

## 2. Distinguish a divisor port from an aliquot step

The first new neighbor at 20 is its proper divisor 5, and the first new neighbor at 30 is its divisor 6. This is a uniform pronic rule:
\[
 n=k(k-1)\quad\Longrightarrow\quad k\mid n,\qquad n+k=k^2.
\]
For \(k\ge3\), \(k\) is the first available neighbor in ascending square-sum order. Conversely a new contact from \(n\) to the very root \(k\) of its edge sum forces \(n=k(k-1)\). At the two composite coincidences this gives \(4\cdot5\leftrightarrow5\) and \(5\cdot6\leftrightarrow6\), consecutive pronic sources.

More generally fix an integer quotient \(a\ge2\), and let \(h\) be the squarefree part of \(a+1\). All names of genuine new proper-divisor contacts in that quotient have the form
\[
 d=h r^2,\qquad n=a h r^2,\qquad r\ge1.
\]
Indeed the square test for \(n=ad\) is \((a+1)d\) square, which matches prime-exponent parities exactly. This parameterizes actual contacts, not merely equal values of sums.

For the prior two-prime excess-two family \(n=2^a q\), \(a\ge2\), \(q=2^{a+1}-3\) prime, the odd part \(q\) itself is a square-sum neighbor **only at \(n=20\)**. A contact would require \(q(2^a+1)\) square, so \(q\mid2^a+1\); for \(a\ge3\) we have \(q>2^a+1\). The \(a=2\) case gives \(q=5\) and sum25. This is separate from the [old square-sigma guard](../session83_aliquot_divisor_grammar_20261028/SQUARE_EXCESS_OBSTRUCTION.md): \(20\to22\) is **not** a square-sum edge since \(20+22=42\) is not a square. Indeed among all the edge-count coincidences the only actual positive simple aliquot edge is \(3\to1\); the \(n=1\) successor is 0, and the \(n=30\) edge-sum would be \(72\).

## 3. Why the 20-to-30 bridge is isolated arithmetically too

For a prime \(p>3\), multiplicativity gives
\[
 s(4p)=3p+7,\quad \sigma(4p)=7p+7,\quad s(6p)=6p+12.
\]
Therefore \(s(6p)=\sigma(4p)\) iff \(p=5\). This is the unique bridge on the common-prime chart \((4p,6p)\). It is not the earlier inverse-aliquot collision: \(s^{-1}(22)=\{20,38\}\), while \(\sigma^{-1}(42)=\{20,26,41\}\) in the old certified fibres. Here the new identity puts 30 into a third role: its *proper* divisors sum to the *total* divisor sum at 20, and that same 42 counts actual square-sum edges.

In short, the operand, the aggregate, and the edge predicate need separate fields. The coincidence of the aggregates is complete; the proper-divisor contacts have their own infinite grammar. Run node verify.js for the cutoff census and the marked graph transitions.
