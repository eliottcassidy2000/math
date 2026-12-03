# Overnight check: lower the seven-term tail by using the constrained Euler factors

**Finite endpoint:** every integer through **28,292,467,202,661,968,860,108,343,650,113** has a seven-term witness. **Upper threshold:** Every integer \(N>\exp(8{,}562{,}770)\) is a sum of seven positive octahedral numbers. This improves [the quaternion-rotation cutoff](../pollock_quaternion_rotation_cutoff_20261203/) \(\exp(8{,}926{,}520)\). The new savings are in the divisor estimate, not a fresh quaternion graph. The analytic and finite ranges are still disjoint.

We retain the notation of [Brady's paper](https://arxiv.org/abs/1509.04316) and the previous two cutoffs: \(M=rm\) is a candidate quaternion norm with \(r=83\cdot91\cdot99\), \(L=\log M\), and \(m\) is one of the two permitted ternary residuals. In particular
\[
 5\nmid M,\qquad v_2(4M)\in\{2,3\}.
\]
The older universal Euler-product bound did not need to use either restriction.

## 1. Use the actual possibilities at 2 and 5

Write \(F_1,F_2\) for the multiplicative auxiliary functions from Brady's Lemma 17. For either function, the local factor at a prime power \(p^e\) is
\[
 F_w(p^e)=
 \sum_{i+2j\le e}(i+1)2^{[i>0]}(2j+1)^2 w^{[j>0]}
 p^{-\lceil i/2\rceil-j},
 \qquad w=2\text{ for }F_1,\quad w=1\text{ for }F_2.
\]
With \(x=1/p\), its increasing infinite majorant is
\[
 A(x)B_w(x)=
 \left(1+\frac{8x}{(1-x)^2}+\frac{2x}{1-x}\right)
 \left(1+w\left(\frac{4x(1+x)}{(1-x)^3}
                    +\frac{4x}{(1-x)^2}+\frac{x}{1-x}\right)\right).
\]
At 2 use the maximum allowed exponent 3, so the factors are at most 35 and \(43/2\), respectively. At 5 the factor is one.

At every other prime let \(\kappa=1/2{,}000{,}000\) and bound the supremum of \(F_w(p^e)p^{-\kappa e}\). The exact values for \(e=1,2,3\) follow from the local sum; for \(e\ge4\) use \(A(x)B_w(x)p^{-4\kappa}\). The rational replay upper-bounds logarithms by \(F-1\) at primes at least 500 and lower-bounds \(\log p\) by \(0.69\lfloor\log_2 p\rfloor\). The full local log is bounded with rational logarithm enclosures at smaller primes. Above five million no factor contributes: \(A(x)B_w(x)-1\le29/p<\kappa\log p\), where the \(29/p\) estimate follows from coefficient positivity and the check at \(p=5{,}000{,}000\). The two sums of local log ceilings, including 2, are less than \(55.724\) and \(40.171\). Undoing the exponent penalty on the odd part costs at most \(M^\kappa\). In particular
\[
 F_1(4M)\le e^{55.73}M^\kappa,\qquad F_2(4M)\le e^{40.18}M^\kappa.
\]
The proof is a finite prime sieve and certified inequalities, not an assumption on which primes divide an individual residual.

## 2. Keep the squarefree restriction and sieve a second simplex

There are two other savings in the proof of Brady's Lemma 17, pp. 26–28 of the preprint. Keep the notation \(\alpha,\beta,G_4,G_8\) of the [sieved-simplex note](../seventeen_octahedral_sieved_simplex_and_tournaments_20261203/), now with primes through 239 as in the previous rotation cutoff.

1. In \(S_1\), use
\[
 \sum_{k\le X}\frac{2^{\omega(k)}}{\sqrt k}
 \le 2\sqrt X\sum_{\substack{d\le X\\ d\ {\rm squarefree}}}\frac1d .
\]
Indeed \(2^{\omega(k)}\) counts its squarefree divisors and \(\sum_{j\le Y}j^{-1/2}\le 2\sqrt Y\). Separating the small-prime part of the squarefree sum and dominating the rest by the coprime harmonic sum gives a bound \(G_{\mathrm{sf}}(\log X+\beta/\alpha)\), with \(G_{\mathrm{sf}}=\prod_{p\le239}(1-p^{-2})<0.61\). Thus the term associated with \(S_1\) gets another factor \(0.61\).
2. In the leading term of \(S_2\), apply the \(G_4\) divisor simplex estimate to the inner progression bound's harmonic sum \(\sum_{x\le K(d)^{3/16}}\tau(x)^2/x\), in addition to its application to the outer \(f\)-sum. This introduces a second \(G_4/4!\). The error term of that progression estimate is unchanged.

The former substitution is at the line before \(S_1\)'s bound by \(\log(e^3 M)\); the latter is at the displayed \(K(d)/(xf')\) term on page 26, and does not change that page's \(+1\) term. Because \(K(d)\) and the \(S_1\) cutoff are at most \(6M^{1/2-\tau}\), the common logarithm shift \(12510\) absorbs all added shifts. For the \(f\) sums use \(\log4+(128/3)\beta/\alpha<12510\); for the inner fourth-power sum use \(2\log6+(128/3)\beta/\alpha<12510\); for the squarefree sum use \(2\log6+2\beta/\alpha<12510\). Keeping the previous \(G_8<0.00836\) and \(G_4<0.6084\), Brady's divisor sum is accordingly bounded by
\[
 M^{1/2-\tau+\kappa}
 \left(\frac{0.61(0.00836)e^{67.08}(L+12510)^9}{8!}
      +\frac{(0.6084)^2e^{70.52}(L+12510)^8}{(4!)^2}\right)
 +e^{13667}(L+12)^6 M^{1/2-1/160}.
\]
The final summand is untouched.

## 3. Convert the savings into the cutoff

Use \(\tau=1/27600,\epsilon=1/6000000\) and \(C=12\epsilon/(11(22/7))\), the exact class-number product bound and quaternion rotation replay from the predecessor. Put \(b=B_{\rm upper}/(CM^{1/2-\epsilon})\); for the displayed three terms \(S_i\) put \(a_i=96S_i/(CM^{1/2-\epsilon})\). Suffice to have \(2b+\sum b a_i<1\), by Brady's Lemma 9. At \(L=5{,}708{,}500\) the respective four log ceilings are below \(-8,-0.05,-3.6,-100\). The terms decrease thereafter and their sum is less than one, as checked by rational arithmetic. Thus the two-candidate ternary threshold is \(\exp(5{,}716{,}000)\). The exact scale/positivity argument transfers it to \(3L/2+20=8{,}562{,}770\) in the octahedral exponent. See [cutoff.py](cutoff.py) for the prime sieve, numerical bounds, and scale conversion; the shared graph certificate is in the predecessor.


## 4. Finite end: four terms through sixteen billion, then three covering lifts

The [prior four-window calculation](../pollock_vitali_four_window_atom_20261203/) verified the four-term layer through four billion, and retained the 180 five-term and 12 six-term exceptions from the earlier billion seed. Here the bitset is run to **16 billion**. Its entire four-term exception list is unchanged: 46,431 exceptions, largest 65,285,683, with the same SHA-256 digest for the one-value-per-line list
\[
 \texttt{559eb5cc4b570002475793c110ef0a0fc9d31316c6d140d660bfccd512c16beb}.
\]
This is a finite statement, not a claim that the list is globally complete. The old finite-hole intersections at the small large-summand indices are unchanged; the new run and [cover.cpp](cover.cpp) recheck all 210,798,508 relevant cases and the two that use the fourth window. At larger indices the predecessor residual lies beyond the entire four-term hole set. The successive endpoints are:
\[
\begin{array}{c|r|r}
\text{budget}&\text{last large index}&\text{inclusive height endpoint}\\\hline
5&89{,}260&474{,}126{,}232{,}754{,}140\\
6&15{,}396{,}853&2{,}433{,}350{,}760{,}763{,}246{,}628{,}193\\
7&34{,}880{,}874{,}133&28{,}292{,}467{,}202{,}661{,}968{,}860{,}108{,}343{,}650{,}113 .
\end{array}
\]
The first two rows retain their previous small exceptions. The third row has none. Each lift spends one positive term, so these estimates do not warrant applying the lift infinitely at seven terms.

    g++ -O3 -march=native -fopenmp layer.cpp -o layer
    OMP_NUM_THREADS=8 ./layer o 16000000000 4 > holes.txt
    g++ -O3 cover.cpp -o cover
    ./cover holes.txt
    python3 cutoff.py

The 16-billion run uses about 4 GB for its two bitsets. Optional environment variable WORD4 enables an equivalent fourth layer that stops processing each destination word as soon as all its positions are filled. That variant was cross-checked at the one-billion seed; the 16-billion certificate reported above used the default streamed layer.
