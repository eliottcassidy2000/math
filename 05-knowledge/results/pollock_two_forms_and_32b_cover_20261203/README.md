# Seven octahedral numbers: two smaller quaternion graphs

**All residues:** Every integer \(N>\exp(6{,}795{,}020)\) is a sum of seven positive octahedral numbers.

**Nonzero residues modulo 5:** The stronger bound is \(N>\exp(5{,}025{,}020)\).

The construction replaces the fixed form \(83x^2+91y^2+99z^2\) in [Brady's proof](https://arxiv.org/html/1509.04316v2) by \((57,77,97)\) for the four nonzero residue classes and \((69,77,109)\) for zero. Each smaller quaternion graph still has at least 192 good vertices. The two changes that make this possible are using *all* allowed singleton residue classes modulo five and picking the ternary form by the residue of the target. The finite endpoint also rises to **295,555,185,316,639,720,427,067,992,706,155**, about 10.45 times the preceding endpoint. The finite range and the analytic tail still do not meet.

## 1. The singleton now fits below \(96T\)

Let \(O(x)=(2x^3+x)/3\). For a form with positive odd coefficients \(a,b,c\), set \(r=abc\), \(B(T)=2\sum_{v\in\{a,b,c\}}O(vT)\). If \(T\) is 2,3-smooth, there is a residue class of \(u\bmod48T\) on which any prescribed value of \(O(u)\bmod16T\) is attained. At 2 the polynomial is bijective at every power by digit lifting (odd derivative); at 3 use \(u=3y\), for which \(O(3y)=18y^3+y\) is bijective at every power of 3. Prescribe \(O(u)\equiv N-B(T)-4Tm_0\bmod16T\) for \(m_0=r\bmod4\) and for \(m_0=2\bmod4\), separately.

Write \(t=T\bmod5\), a nonzero residue. For one of these two classes pick a base representative \(u_0\), then look at \(u_0+48Tj\). The permissible \(j\) are those for which
\[
 r\{N-B(T)-O(u_0+48Tj)\}\equiv\pm4t\pmod 5.
\]
The two possible signs are both allowed. Changing \(u_0\) shifts the list of \(j\) cyclically modulo 5; test it with \(u_0=0\). For the rows below the largest cyclic gap is at most 2, so each choice of \(m_0\) admits a representative \(0<u\le96T\). In both cases \(M=r(N-B(T)-O(u))/(4T)\) satisfies \(M\equiv\pm1\bmod5\), ensuring that \(-M\) is a nonzero square modulo 5. The two \(M\)'s are \(1,2\bmod4\), respectively, and therefore have different squarefree parts.

| \(N\bmod5\) | \((a,b,c)\) | \(t\) | Allowed \(j\) at \(u_0=0\) |
| --- | --- | --- | --- |
| 0 | (69,77,109) | 1 | 0,1,3 |
| 1 | (57,77,97) | 3 | 1,2,3,4 |
| 2 | (57,77,97) | 4 | 0,1,3 |
| 3 | (57,77,97) | 1 | 0,1,3 |
| 4 | (57,77,97) | 1 | 0,2,4 |

For the first (nonzero-residue) form use \(N^{1/3}/141<T<N^{1/3}/139\); for the other use \(N^{1/3}/159<T<N^{1/3}/151\). The scale can be picked in each requested residue modulo 5: choose the largest power \(2^{4k+i}\) below the top edge with \(2^i\equiv t\bmod5\), then multiply at most 400 times by \(3^{212}/2^{336}\). This ratio is \(1\bmod5\), is between \(1.008\) and both interval ratios, and its 400th power exceeds 16. The powers of 2 stay nonnegative at the cutoffs used here. Write \(L_0\) for the form's lower bound on \(\log M\). When \(\log N>3L_0/2+20\), both scales give \(T^2>\exp(L_0)\). The endpoints of the intervals verify, for each prescribed \(u\),
\[
 e^{L_0} < m=\frac{N-B(T)-O(u)}{4T}<a^3T^2.
\]
Indeed the lower endpoint of \(N/T^3\) exceeds \(4\sum v^3/3+2(96)^3/3+4+(2/3)\sum v+32\), and the upper endpoint is below \(4\sum v^3/3+4a^3\). Once the ternary form represents \(m\), all three coordinates have absolute value \(<aT\) because \(a\) is the smallest coefficient. So the six indices \(aT\pm x,bT\pm y,cT\pm z\) are positive. With \(u\) they give \(N\) by \(O(vT+x)+O(vT-x)=2O(vT)+4vTx^2\).

## 2. Prove enough quaternion words are tourists

Use the [projective-line model and rotation quotient](../pollock_quaternion_rotation_cutoff_20261203/), now for the two displayed values of \(r\). Brady's Lemmas 6 and 7 use only the corresponding orthogonal bases, properness, and \(5\nmid r\), so the same implication from tourists to primitive ternary representations applies. The size-\(r\) right-unit classes are identified by their lines at the prime powers dividing \(r\); the norm-5 generators act on those lines. The four integer quaternion representatives for each form are in the replay. For each representative \(R\) the auxiliary witness script finds three pairwise orthogonal vectors perpendicular to \(R\) with the indicated squared norms. These generate the full orthogonal Hurwitz lattice: its covolume is \(\sqrt r\) since the integral homomorphism \(x\mapsto 2R\cdot x\) is primitive (the program checks this on the standard generators) and the Hurwitz lattice has covolume \(1/2\). The covolume of the three orthogonal vectors is also \(\sqrt r\). Signed coordinate permutations preserve the lattice and yield the claimed good sites.

The exact \(100\)-step rounded comparison-vector test gives:

| Coefficients | Vertices | Good | Directed-state orbits | Lower bound on \(-\log_5 q\) |
|---|---:|---:|---:|---:|
| (57,77,97) | 752,640 | 192 | 188,160 | 0.00015665 |
| (69,77,109) | 1,013,760 | 192 | 253,440 | 0.00011778 |

The two weights and quotient permutations are checked by [graph.js](graph.js). If \(\gamma\) is the certified lower bound in the last column, the same union bound gives \(B_{\rm bad}\le 8{,}000{,}000\,M^{(1-\gamma)(1/2+\tau)}\), taking \(s\) with \(M^{1/2+\tau}\le5^s<5M^{1/2+\tau}\). Here \(\tau=1/24000\).

## 3. Bound the collision sum, including the sum over levels

Retain the constrained Euler factors and small-prime harmonic bounds of [the preceding overnight certificate](../pollock_overnight_euler_and_16b_cover_20261203/), with \(\kappa=1/2000000\), \(U=L+12510,\ L=\log M\). In particular \(F_1(4M)\le e^{55.73}M^\kappa\), \(F_2(4M)\le e^{40.18}M^\kappa\). This calculation counts the \(5\)-adic levels separately, with an explicit factor \(L+12\) bounding their number. Here are details so the estimate does not depend on dropping a level factor from the proof of Lemma 17.

Fix a level \(j\) and a divisor \(g\mid4M\) after writing \(c=5^j gk\), \(g=(4M,c)\) in Brady's collision sum. Write \(\beta=3/16\), \(K_0=(16/3)^{13}\), \(H=M^{1/2-\tau}\), \(X=6H/(5^jg)\), \(Y=4M5^j/(5^sg)\), \(F=(4M/g)^\beta\); then \(\sqrt{XY}\le2\sqrt6 H/g\). Skip levels with \(X<1\). The expansion by Lemma 16 costs \(2K_0\tau(g)2^{\omega(g)}g^{[1/2]}\), where \(x^{[1/2]}\) is the largest integer whose square divides \(x\). Fix the resulting \(f\le F\), and put \(h_f=(f,4M/g)^{[1/2]}\).

* In the part \(d\ge f\), Brady's root bound gives at most \(2^{1+\omega(f)}h_f\sqrt{Y/k}/f\) choices per \(k\). The squarefree-divisor bound for the \(k\) sum is at most \(2\sqrt X\,0.61 U\). Thus the other coefficient, before summing \(f\), is \(8\sqrt6\,(H/g)\,2^{\omega(f)}h_f/f\) times \(0.61U\). The sieved harmonic sum over \(f\), after the usual split \(f=h_f^2 f_0\), contributes at most \(0.00836(\beta U)^8/8!\) times the \(h_f\)-factor of \(F_1\). The constant \(16K_0\sqrt6\,\beta^8\) is below \(e^{13}\).
* In the part \(d<f\), the \(k\)'s satisfy one progression modulo \(f/(f,4M/g)\). Its valid residues are units at the primes dividing that modulus, so imposing any divisor \(x\) of \(k\) costs at most \(K(d)/(xf')+1\) with \(K(d)=\min(X,Y/d^2)\), \(f'=f/(f,4M/g)\). Lemma 16 on \(2^{\omega(k)}\) costs another \(K_0\). Use the sieved fourth-power harmonic bound at \(K(d)^\beta\), giving \(0.6084(\beta U/2)^4/4!\), and the bound at \(F\), giving \(0.6084(\beta U)^4/4!\). The integral of \(K(d)\) is \(2\sqrt{XY}\); the divisibility restriction on \(d\) reduces the integral by the reciprocal of its step. This cancels \((f,4M/g)\) from \(1/f'\), leaving \(h_f/f\) and then \(F_2\). The constant \(8K_0^2\sqrt6\,\beta^8/16\) is below \(e^{31}\).
* The progression's \(+1\) costs at most \(f X^\beta (L+12)^3\) after summing \(d<f\). Summing the \(\tau(f)^2f\) weights costs at most \(F^2(L+12)^3\). The remaining \(g\)-sum is bounded by \(e^{13634}M^{1/40}\) as in Brady's Lemma 17; the other constant \(2K_0^2\cdot 4\cdot6\) is below \(e^{48}\). Here \(F^2 X^\beta\) contributes \(M^{15/32}/g^{9/16}\) at most a constant times, and we dropped the favorable factors depending on \(j,\tau\).

Multiplying each of the three bounds by \(L+12\) counts every active \(j\). In the first two use \(L+12\le U\). This gives the usable upper bound
\[
 S\le
 M^{1/2-\tau+\kappa}
 \left[
 \frac{0.61(0.00836)e^{68.73} U^{10}}{8!}
 +\frac{(0.6084)^2 e^{71.18} U^9}{(4!)^2}
 \right]
 +e^{13682}(L+12)^7 M^{1/2-1/160}.
\]
The factors \(2^{\omega(f)}\) and squarefree weights were kept only where needed.

By Lemma 10, at least one of the two candidates has \(t(M)\ge C\,M^{1/2-\epsilon}\) where \(\epsilon=1/5000000,\ C=12\epsilon/[11(22/7)]\); the prime product lower bound for the smaller \(\epsilon\) of the predecessor still applies by monotonicity. The possible \(M\)'s have different squarefree parts. Using this lower bound in the full Cauchy estimate of Lemma 9, as in the preceding certificate, it suffices that \(2b+b(a_1+a_2+a_3)<1\), with \(b=B_{\rm bad}/(CM^{1/2-\epsilon})\) and \(a_i=96S_{i,\rm upper}/(CM^{1/2-\epsilon})\). At \(L_0=3{,}350{,}000\) for \((57,77,97)\) and \(L_0=4{,}530{,}000\) for \((69,77,109)\), the four log ceilings in thousandths are respectively
\[
 (-89086,-2841,-6886,-7218390),\qquad
 (-44066,-3154,-7500,-14546022).
\]
All four terms decrease thereafter. The rational replay bounds the sum by less than one using the elementary exponential series. A usable quaternion with tourist conjugate therefore exists. Apply the positive-window identity above to finish.

## 4. Double the four-term seed

The exact bitset recurrence from the preceding certificate ran through \(32{,}000{,}000{,}000\) with the word-major fourth layer. That layer unions shifted copies of the three-term table, stopping a destination word only when all sixty-four positions are represented. The fourth layer still has exactly 46,431 holes, with maximum 65,285,683. The one-hole-per-line SHA-256 digest is unchanged: **559eb5cc4b570002475793c110ef0a0fc9d31316c6d140d660bfccd512c16beb**. The three-term layer has 26,885,248,311 holes, including the right endpoint.

The exact predecessor-window replay rechecks all 210,798,508 low-index cases. The fourth-choice targets remain 1,363,409,645 and 2,305,016,613. The three lifts give the inclusive endpoints below. The five- and six-term lifts retain the certified small exceptions of the predecessor; the seven-term row has none.

| Budget | Last large index | Inclusive endpoint |
| --- | ---: | ---: |
| 5 | 126,362 | 1,345,143,213,718,218 |
| 6 | 25,933,985 | 11,628,308,821,653,540,104,165 |
| 7 | 76,250,602,691 | 295,555,185,316,639,720,427,067,992,706,155 |

## Reproduction

    python3 witnesses.py
    node graph.js
    python3 cutoff.py
    g++ -O3 -march=native -fopenmp layer.cpp -o layer
    OMP_NUM_THREADS=8 WORD4=1 ./layer o 32000000000 4 > holes.txt
    tail -n +3 holes.txt | sha256sum
    g++ -O3 cover.cpp -o cover
    ./cover holes.txt

The larger form for residue zero is still the bottleneck. The compact-form search can be replayed with the optional enumeration program; it is for discovery, not necessary for the certified bounds. This remains a large-height theorem, not a resolution of the finite gap.
