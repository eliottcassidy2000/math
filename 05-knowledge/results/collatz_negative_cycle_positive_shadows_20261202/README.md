# Negative Collatz cycles leave measurable shadows on positive starts

This follows the [signed modular trace and blind-bit decoder](../collatz_signed_modular_blind_probes_20261202/README.md). The proposed sign glue uses \(T_+\) on magnitudes of both halves, so the three literal \(T_-\) cycles through 1, 5 and 17 do not occur on either magnitude sheet. Nevertheless the negative \(T_+\) cycles leave an exact nonuniform signature, through **positive starts with the same parity words**. A modular shadow is not an orbit crossing zero.

## 1. A positive cylinder shadows each negative cycle

Let \(x_*\) be a negative point of a shortcut \(T_+\) cycle of length \(\ell\) with \(c\) odd steps. The map on its parity word has slope \(3^c/2^\ell\) and positive intercept. Since its fixed point is negative, \(3^c>2^\ell\). The parity-word lift shows that for any \(q,t\ge1\) with \(x=x_*+2^{q\ell}t>0\), the first \(q\ell\) steps follow precisely the negative cycle's repeated word and
\[
                T_+^{q\ell}(x)=x_*+3^{qc}t .
\]
All actual integer iterates stay positive. Put \(q=\lceil a/c\rceil\). This is a class of positive starts of relative frequency \(2^{-q\ell}\) that all land at \(x_*\bmod3^a\). In the finite experiment uniform on a full period modulo \(2^{q\ell}3^a\), the landing probability at that residue exceeds the uniform benchmark \(3^{-a}\) by a factor at least
\[
                      2^{-\ell}(3/2^{\ell/c})^a .
\]
Thus each cycle guarantees exponential enhancement as \(a\) grows. The verified pairs \((\ell,c)\) are \((1,1),(3,2),(11,7)\), for the cycles through \(-1,-5,-17\). This is a lower bound at specified observation times, not the full distribution or a statement that these cycles are the only sources of the enhancement.

The shortest cycle even targets the predecessor of a lost decision. All positive starts \(x\equiv2^a-1\bmod2^{a+1}\) take \(a\) odd steps and one even step, reaching \(-1/2\bmod3^a\), the blind residue. The smallest start simply runs from \(2^a-1\) to \(3^a-1\) in \(a\) odds, then halves. The fraction of starts in this binary cylinder is exactly \(2^{-a-1}\).

## 2. The actual average number of probes, including moduli divisible by three

Let \(m=3^a d\) be odd with \((3,d)=1\). Start uniformly over a full period modulo \(2^k m\). The finite parity-vector bijection says the \(k\) branch bits are independent fair coins, independent of the initial residue modulo \(m\). By the earlier exact fibre theorem, the number of blind visits is also the conditional number of unrecovered parity bits for that trace.

Modulo \(d\), either branch permutes the residues, so the coordinate stays uniform even conditional on all branch choices and the mod-\(3^a\) process. Modulo \(3^a\), couple two walks with the same bits. Each odd step inserts one additional factor of 3 into the difference, and the even steps preserve that divisibility. After \(a\) odd steps the starts coalesce. This proves uniqueness of the stationary law \(\pi_a\) used below. Its combination with the uniform law on \(d\) is stationary. With \(b_a=\pi_a(-1/2)\) for \(T_+\), the expected number of probes obeys
\[
                   \left|\mathbb E B_k-kb_a/d\right|\le 2a/d .
\]
Indeed the difference at time \(j\) is bounded by \(\Pr(\tau_a>j)/d\), where \(\tau_a\) is the waiting time for \(a\) fair odd choices, of mean \(2a\). For \(T_-\) negate the residues, so the blind mass is unchanged. At \(a=0\), set \(b_0=1\) and the prior exact \(k/d\) law is recovered.

To compute \(\pi_a\), condition on the most recent odd step followed by its run of evens. If it is \(j\) steps back, the weight is \(2^{-j}\), and the state evolves by \(r=(3x+1)/2^j\). This is the last-odd version of the [3-adic Syracuse law in Tao, Remark 1.13](https://arxiv.org/html/1909.03562):
\[
 \pi_a(r)=\sum_{\substack{j\ge1\\2^j r\equiv1\ (3)}}2^{-j}
       \pi_{a-1}\!\left((2^j r-1)/3\right),\qquad\pi_0(0)=1.
\]
On the right only the residue modulo \(3^{a-1}\) matters. One can group \(j\) in periods \(L=2\cdot3^{a-1}\), giving weight \(2^{L-j}/(2^L-1)\) to a phase \(1\le j\le L\). The replay checks the stationary equations with integers through \(a=6\). In particular
\[
             b_1=1/3,\qquad b_2=11/63,\qquad b_3=23285/262143 .
\]
Starting uniformly modulo 27, the exact finite transition computation (reported numerically) gives about **8.699** blind visits in 100 transitions, not the **3.704** predicted by assuming the residue stays uniform.

An all-order comparison is
\[
            \tfrac13\,2^{-(a-1)}\le b_a\le \tfrac13(4/7)^{a-1}.
\]
For the lower bound, only an even step lands at the blind residue, hence \(\pi_a(-1/2)=\pi_a(-1)/2\); the odd branch feeding \(-1\) contributes at least \(\pi_{a-1}(-1)/2\). For the upper bound let \(M_a\) be the maximum on residues \(2\bmod3\); the even-branch equation makes the other unit class's maximum \(M_a/2\), and nonunits have zero stationary mass. At \(r\equiv2\bmod3\) the last-odd formula uses odd \(j\). The three phases modulo 6 have weights \(32/63,8/63,2/63\). Their lower-level arguments have different residues modulo 3, so at most one phase uses each of the two unit-class maxima. Thus \(M_a\le (32+8/2)M_{a-1}/63=(4/7)M_{a-1}\). As \(M_1=2/3\) and \(b_a\le M_a/2\), this gives the bound. The exponent of the true mass is not determined here.

## 3. An optional robustness result for the entropy analogy

If there are \(b\ge1\) independent blind bits and a raw query reads one of them, exactly \(2b+1\) adaptive queries are necessary and sufficient in the worst case with one adversarial false answer. Read each twice and check the unique disagreeing pair a third time. For the lower bound, an honest transcript must read each bit at least twice, or changing that bit and lying when queried could mimic it. If the honest transcript already needs more than \(2b\), the bound holds. Otherwise on its final query make the answer disagree with the earlier read of that bit; both true values can produce this perturbed transcript with one lie, and another query is necessary. Nonadaptive raw schedules need \(3b\), since each bit must separately survive an error. For \(b=1\) this describes repeating the distinguishing six-site entropy probe, not an error bound for arbitrary checks that can combine several bits.
