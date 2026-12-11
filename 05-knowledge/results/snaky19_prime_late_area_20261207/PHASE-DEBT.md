# Which bit of a Collatz history does the Snaky clock retain under actual late debt?

Fix an admissible prime ledger, with signed deficit $F(t)=t/\varphi(q)-\mu_d(t)$, and let $D(Z)=\int_Z^{2Z}F(t)_+dt$. Mark physical time by $n=\lfloor t\rfloor$. Read the first $h\ge1$ parity bits $Q_h(n)$ of the accelerated Collatz trajectory from **this starting integer**. At time $n$ also read the normalized staircase-fork observable after $10n$ edits, namely $s_n=14^n\bmod19$. This is the same multiplier as the balanced inverse Collatz pair, and one can recover the second walk reading from $s_n$. The marking uses the time when debt accrues. A receipt can arrive only at a much more restricted set of times. [Native two-reading theorem](../nim39_fraction_dynamics_20261210/SNAKY-CLOCK.md) · [Ledger and positive-area identity](SPECTRAL-AREA.md)

**PROVED.** In every period of $9\cdot2^h$ integer times, the pair $(Q_h(n),s_n)$ visits exactly once each of the $9\cdot2^h$ pairs $(w,s)$ satisfying
$$
                     (s/19)=(-1)^{w_0}.
$$
Here $(s/19)$ is the quadratic character and $w_0$ is the low bit. The map $n\mapsto Q_h(n)$ is a permutation modulo $2^h$ with low bit $n\bmod2$. Also $14=2^7\bmod19$ is primitive, so $s_n$ identifies $n\bmod18$ and its quadratic character is $(-1)^n$. The assertion follows from the Chinese remainder theorem with $\gcd(18,2^h)=2$. Uniform time gives precisely **one bit** of mutual information. Using the 19-phase Rule 90 state on the 37-circle instead of the order-18 multiplier phase gives a literal uniform product, since $\gcd(19,2^h)=1$. [The 37-circle experiment](../nim39_fraction_dynamics_20261210/SHORTEST-19.md)

**PROVED using the cited fixed-clock spectral input.** Let $L=o(Z)$ be the period in either experiment; $h$ may grow with $Z$. Weight the label seen at each $t$ by $F(t)_+dt$. As a finite measure on labels it equals $D(Z)$ times the uniform compatible-pair law, up to $o_{q,d}(Z^{3/2})$ in total variation, uniformly over all sets of labels. The same absolute conclusion holds for every mass-age threshold simultaneously after replacing the density by $(F(t)-A\sqrt Z)_+$ and $D(Z)$ by its integral, $A\ge0$. Thus selecting particular Snaky readings or whole families of Collatz histories cannot concentrate extra leading-order early or old debt beyond the exact parity overlap. The input is the fixed-clock explicit formula with Dirichlet zeros on the critical line. [Proof of the local spectral estimate and its arithmetic input](SPECTRAL-AREA.md)

On any sequence of bands with $D(Z)\ge cZ^{3/2}$ for a fixed $c>0$, normalization by the actual bill gives probability measures converging in total variation to the stated compatible-pair laws. Their mutual informations consequently tend to one bit for the staircase multiplier and zero for the 19-period automaton state. The conclusion remains valid with a growing Collatz alphabet: couple the measures with disagreement probability $e$ and use the conditional-entropy continuity bound $|H(S\mid W)-H(S'\mid W')|\le 2h_2(e)+2e\log_2(19)$ for the fixed smaller alphabet. This follows by conditioning on the disagreement bit in the coupling. Bands of vanishing normalized cost still obey the absolute measure bound. For fixed $h$ the same probability conclusion follows *without a zero hypothesis* as soon as $D(Z)/Z\to\infty$, by the bounded-variation estimate below.

## A quantitative test for arbitrary time masks

Let $b$ be measurable with $|b|\le1$ on $[Z,2Z]$, put $B(s)=\int_Z^s b(t)\,dt$, and $\delta=\min(1,(1+\sup|B|)/Z)$. Then, uniformly for $A\ge0$,
$$
 Z^{-3/2}\left|\int_Z^{2Z} b(t)(F(t)-A\sqrt Z)_+dt\right|
 \ll_{q,d}\sqrt\delta\,\log(2/\delta)+\frac{1+\log Z}{\sqrt Z}.
$$
A bounded test of a periodic label minus its uniform mean has primitive $O(L)$, uniformly in the number of labels and the test, after scaling to have norm at most one. Taking the supremum over tests gives the preceding total variation statement. For $2^h\le Z^{1-\eta}$ the normalized error is $O_{q,d,\eta}(Z^{-\eta/2}\log Z)$ for both clocks.

For the proof, approximate $F(t)/\sqrt t$ by its symmetric height-$T$ zero sum $G_T(\log t)$. On the scaled interval $1\le v=t/Z\le2$ the existing Gram bound gives a uniform $L^2$ approximation error $O_{q,d}(\log(2T)/\sqrt T+(1+\log Z)/\sqrt Z)$. The same Gram inequality applied to the derivative coefficients $i\gamma c_\gamma$ gives $\|G'_T\|_{L^2([u,u+\log2])}\ll_{q,d}\sqrt T\log(2T)$ for every translate $u$: each unit frequency block has absolute coefficient sum $O_{q,d}(\log(2+|j|))$ up to $T$. Hence the total variation of $(\sqrt v G_T(\log Z+\log v)-A)_+$ on $[1,2]$ is $O_{q,d}(\sqrt T\log(2T))$. Its endpoint is bounded by the same quantity from its $L^1$ norm and variation, uniformly for $A\ge0$. Integrate the finite sum's positive part against $b(Zv)$ by parts, paying $O_{q,d}(\delta\sqrt T\log(2T))$. Its substitution error costs at most the displayed $L^2$ error because positive part is 1-Lipschitz. Take $T=\max(2,1/\delta)$.

There is a second bound with no critical-line input, $O(Z\sup|B|)$ for the unnormalized integral. The total variation of $F$ on the band is at most $Z/\varphi(q)+\mu_d(2Z)\ll Z$ by the elementary Chebyshev bound on the unrestricted sum of von Mangoldt weights. The endpoint magnitude of $(F-A\sqrt Z)_+$ is also $O(Z)$. Integration by parts proves the bound. In particular a fixed physical phase period $L$ gives $O(LZ)$ even for the actual prime ledger. As a boundary case, all eligible receipts arrive at time $1\bmod q$, whereas time-integrated accrual spreads among the $q$ unit residue intervals according to the theorem. Receipt-indexed and time-indexed advice can therefore have sharply different information.

## The entropy transition when a parity word spans the band

**PROVED.** At $Z=2^J$ set $h=J-j$ and $k=2^j$ with $j\ge0$ fixed. Each parity word in the band now has just $k$ possible integer lifts. Let the observed cyclic phase have period $p=18$ or 19 and put $b=p/\gcd(p,2^h)$ (9 or 19 for these choices). Along any sequence on which the normalized density $F(Z(1+v))_+/\sqrt Z$ converges in $L^1(0,1)$ to a nonzero profile $A(v)$, the mutual information of the true $Q_h$ word and the phase converges in bits to
$$
 \log_2 p-
 \frac{\int_0^1 s(v) H_2(\pi(v))\,dv}{k\int_0^1 A(v)dv},\quad
 a_l(v)=A((l+v)/k),\quad s(v)=\sum_{l=0}^{k-1}a_l(v),\quad
 \pi_e(v)=\frac{\sum_{l\equiv e\ (b)} a_l(v)}{s(v)} .
$$
Take a zero integrand at $s=0$. Here $H_2$ is Shannon entropy in bits. Such convergent subsequences exist whenever the normalized bill stays bounded below: the truncated zero sums have compact translation orbits and converge uniformly in the local $L^2$ translation norm. The same limits hold if each due lot is weighted by its full eventual waiting bill, by the quantile comparison. [Deadline booking theorem](DEADLINE-QUANTILES.md)

For the proof relabel each observed parity word by its unique residue $x\bmod N$, $N=2^h$. Its possible times are $Z+x+lN$, $0\le l<k$. Two of these have equal phase precisely when $l$ agrees modulo $b$. Relabeling the phase bins for a fixed $x$ leaves conditional entropy unchanged. In the coordinate $v=x/N$, the bin masses are exactly integrals of the scaled densities $a_l$ over grid cells of width $1/N$, with the common Jacobian $1/k$. After rescaling these are the finite-mesh conditional expectations of an $L^1$-convergent density vector; cell averaging converges in $L^1$ by approximation by continuous functions. Conditional entropy of the finite $b$-valued label is continuous in total variation uniformly in the auxiliary coordinate, as above. The fixed-period estimate makes the marginal phase uniform in the limit. This yields the formula.

It gives the sharp lower bound $I\ge\log_2 p-\log_2(\min(k,b))$ in the limit. In particular at full width $h=J$ the phase is a deterministic function of the word and the limit is $\log_2 p$, even for the order-19 clock that becomes independent at sublinear resolution. The critical formula retains the actual profile $A$; treating the $k$ integer lifts as equiprobable without measuring their overdue weights can change the answer.

**Actual finite band.** At $q=18480$ and $Z=32768$, the only eligible prime powers through $2Z$ are the primes $18481,55441$; the other candidate $36961=23\cdot1607$ has zero von Mangoldt weight. For $d=46199$ both primes split, so the whole band has $F(t)=t/3840$. The probability mass of $n=\lfloor t\rfloor$ is exactly $(2n+1)/(3Z^2)$. For $d=341879$ the first prime instead supplies $2\log18481>65536/3840$ and the whole band has zero positive bill. The following values in bits are computed from the exact rational cell weights of the first clock. No conditioning is defined on the empty bill of the second.

| Parity bits $h$ | Information with 18-phase Snaky reading | Information with true 19-period state |
|---:|---:|---:|
| 8 | 1.000670 | 0.003412 |
| 12 | 1.196531 | 1.274533 |
| 13 | 2.195277 | 2.273280 |
| 14 | 3.190250 | 3.268253 |
| 15 | 4.169925 | 4.247927 |

Run `python3 -B 05-knowledge/results/snaky19_prime_late_area_20261207/phase_debt_example.py` to check the primes and quadratic characters, sum all integer cell masses and reproduce the decimal information values.

## Information in a marked homology class, a tensor product, or separate readings

**PROVED.** The rank-18 rotation $U$ on the 19-fixed locus of the standard $61$-sphere gives one finite information experiment for each auxiliary prime $\ell\nmid36\cdot19$. Use the genuine middle homology $V=H_{29}(B_\ell;\mathbb Z)$ as a vector space over $\mathbb F_\ell$. Select $v$ uniformly, independently of time. Compare the marked observation $(v,U^nv)$ with the ordinary Collatz word $Q_h(n)$. Under uniform time their mutual information in bits is exactly
$$
                 1-\ell^{-84}.
$$
On the rectangular report quotient the answer is $1-\ell^{-24}$. If only the final state $U^nv$ is revealed, the mutual information is **zero** for every time distribution, including the actual prime debt. Uniform randomization of the starting state erases every trace of the time from the terminal marginal. [Construction and full character multiplicities](../prime_cycle_surfaces_20261207/BRANCHED-CLOCKS.md)

For a marked $v$, let $a$ be its orbit length, a divisor of 18. Observing $U^nv$ determines exactly $n\bmod a$. Uniform time gives $\log_2\gcd(a,2^h)$ shared bits with $Q_h(n)$, hence one or zero according as $a$ is even or odd. The odd-period subspace is $\ker(U^9-I)$, of dimension 78 upstairs and 18 downstairs (the full dimensions are 162 and 42). Averaging over the marked uniform state proves both exponents. This uses the integral classes of order $\ell$, with no splitting field or choice of eigenbasis.

A different observation selects a uniformly random labelled eigenmode after passing to a splitting field. Its eigenphase $e^{2\pi i k n/18}$ here records the cyclic character as a complex phase, marking the chosen embedding of the roots of unity. Keep the selected label. Of the 162 modes, 84 have odd $k$; of the 42 surviving modes, 24 have odd $k$. Select $r\ge1$ modes independently with replacement, and compare two readings, both conditioned on all their labels:

| Observation | Full fixed-set homology | Rectangular quotient |
|---|---:|---:|
| All $r$ eigenphases separately | $1-(13/27)^r$ | $1-(3/7)^r$ |
| One phase on their tensor product | $(1-(-1/27)^r)/2$ | $(1-(-1/7)^r)/2$ |

The separate orbit has even period when at least one of the $r$ labels is odd. In the tensor product the character index is their sum modulo 18; the shared bit survives exactly when their parity XOR is one. Independent sampling yields the two formulas. This is the usual one-bit Nim sum acting on actual character observations. Removing 120 modes increases the chance of detecting the bit in a single named mode from $14/27$ to $4/7$, even though it lowers the detection probability on a uniform marked vector.

All four uniform-time tensor values and both marked-vector values hold up to $o(1)$ for times sampled by the actual prime bill when $2^h=o(Z)$ and $D(Z)\ge cZ^{3/2}$, including the full-eventual-wait booking. For fixed marks, every observed orbit label list is a deterministic quotient of the same 18-phase mark. Its conditional alphabet has at most 18 values. The total variation and conditional-entropy bounds above therefore apply uniformly in the marks and in $r$. Average over the marks, which are independent of the original time selection. These are information statements for the actual positive bill under the cited spectral input.
