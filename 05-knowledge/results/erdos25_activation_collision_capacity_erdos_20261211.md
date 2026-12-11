# Erdős #25: activation-weighted collision capacity of an envelope

**Proved, conditional density criterion and finite inverse test.** A periodic envelope for activated hits can be charged by the *compatible divisors actually used at the observation scale*, rather than by its period or number of occupied cells. There is an exact centered Gram test and a lighter reciprocal-row test. The latter works directly with harmonic weights and discounts collisions whose step is close to the current horizon. This does not resolve [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Inheritance: adapt the [finite first-owner variance calculation](erdos25_bounded_distinct_outside_primes_erdos_20261210.md) rather than treating a [periodic startup envelope](erdos25_logarithmic_periodic_envelope_startup_erdos_20261211.md) as an arbitrary packet of residues. The hostile comparison is the [coherent sparse-block natural spike](erdos25_sparse_coherent_blocks_uniform_log_baire_spikes_erdos_20261210.md): envelope measure by itself cannot pay for an activated sample. The sidecar retained here is the actual hit position and the step of a cylinder around it that is entirely in the envelope.

## 1. Project the full class, not just its displayed residue

Let \(U\) be the full profinite union of the rule cylinders, and \(B\) the set of positive integer hits with the required activation. If a full cylinder \(a+m\widehat{\mathbb Z}\) is contained in a periodic set \(E\) of period \(P\), then its image modulo \(P\) is the *entire* coset \(a\bmod d\) with \(d=\gcd(m,P)\). Consequently \(a+d\widehat{\mathbb Z}\subset E\). An observed hit \(n\) of that rule has \(d\le m\le n\). The argument works equally well for any directly supplied witness cylinder of step \(d\le n\) contained in \(E\). An envelope that contains only the **residual** first-hit cells need not contain the full rule cylinder, so projecting a rule in that situation is not justified without a separate witness.

For a finite sample \(S\subset[1,X]\cap\mathbb N\), choose one such witness \(C_n=n+d_n\widehat{\mathbb Z}\) per \(n\in S\). They may have different stage envelopes as long as all lie in a single measurable set \(E\) of Haar mass \(w\). In particular a tail union of periodic envelopes of summable widths suffices, with no common period imposed.

## 2. The finite inverse test

For \(n,t\in S\) let \(g=\gcd(d_n,d_t)\). The centered Gram matrix of the functions \(d_n1_{C_n}\) is
\[
G_{nt}=g\,1_{g\mid n-t}-1.
\]
Indeed their means are one, and CRT gives either their product mean \(g\) or zero. Thus \(G\) is positive semidefinite and, for *any real* vector \(v\),
\[
\frac{1-w}{w}\Big(\sum_n v_n\Big)^2\le v^T G v . \tag{1}
\]
This is Cauchy–Schwarz for \(\sum v_nd_n1_{C_n}\), which is supported in \(E\), with its squared mean separated. This certificate uses only a gcd/compatibility matrix, not the ambient lcm.

For a simpler test let \(M_{nt}=(g-1)1_{g\mid n-t}\), the positive part of \(G\) entry by entry. Fix positive observation weights \(b_n\), put \(H=\sum_{1\le n\le X}b_n\), and define normalized weighted collision rows
\[
D_n=\frac1H\sum_{t\in S}M_{nt}b_t .
\]
When \(0<w<1\), no witness step can be one, and the diagonal ensures \(D_n>0\). For any \(S'\subseteq S\) we may compute these rows using only \(S'\). Then
\[
\boxed{\quad \frac1H\sum_{n\in S'}\frac{b_n}{D_n}\le \frac{w}{1-w}.\quad} \tag{2}
\]
Apply (1) with \(v_n=b_n/D_n\) on \(S'\). The AM–GM inequality in the form \(2/(D_nD_t)\le D_n^{-2}+D_t^{-2}\) yields \(v^TMv\le H\sum_{n\in S'} b_n/D_n\). Cancelling proves (2). The same proof with the rows computed in \(S\) still bounds every \(S'\), by monotonicity. In particular, the observed mass in rows \(D_n\le L\) is at most \(Lw/(1-w)\). If the observed mass is \(\alpha\), at least \(\alpha/2\) lies on rows \(D_n\ge\alpha(1-w)/(2w)\). These are necessary compatibility concentrations, not conclusions about the existence of anomalous samples.

## 3. Harmonic activation and a density criterion

The totient identity \(\sum_{r\mid g,r>1}\varphi(r)=g-1\) gives the exact divisor version of the row:
\[
HD_n=\sum_{\substack{r\mid d_n\\r>1}}\!\varphi(r)
\sum_{\substack{t\in S:\ r\mid d_t\\t\equiv n\pmod r}} b_t . \tag{3}
\]
The inner sum is not a count of every phase with that divisor; it retains the compatible phase and the witness actually chosen at \(t\).

With \(b_t=1\), one has \(D_n\le 2\sum_{r\mid d_n,r>1}\varphi(r)/r\). With \(b_t=1/t\) and \(H=H_X\), activation gives \(t\ge d_t\ge r\). If all the sample comes from rules activating at least at \(A\), set \(B_r=\max(r,A)\). Comparing the sum on that residue progression with an integral gives
\[
D_n\le\frac1{H_X}\sum_{\substack{r\mid d_n\\r>1}}
\frac{\varphi(r)}r\left(\frac r{B_r}+\log\frac X{B_r}\right);
\]
terms with \(B_r>X\) are omitted. The first progression term is at most \(1/B_r\); subsequent terms are bounded by the integral on the preceding intervals of length \(r\). Thus a divisor near the horizon costs \(O(1/\log X)\) times its totient ratio rather than its full natural weight.

For the density application, take nested tails obtained by deleting increasing finite rule prefixes, and cover their full classes by envelopes \(E_J\) with \(w_J=\mu(E_J)\to0\). At each \(X\), assign any valid witnesses to the activated hits of the tail and compute (3). A sufficient condition is
\[
\lim_{L\to\infty}\limsup_{J\to\infty}\limsup_{X\to\infty}
 \frac1H\sum_{\substack{n\in S_J(X)\\D_n>L}}b_n=0 .
\]
For example this holds if the row moments of any fixed positive order stay uniformly bounded for all sufficiently late tails and large horizons. For fixed \(L\), the contribution of the other hits is at most \(Lw_J/(1-w_J)\) by (2). The tail is therefore negligible in the chosen weighting. Finite prefixes are eventually periodic, and their Haar masses increase to \(\mu(U)\). This proves natural density for \(b_t=1\), or logarithmic density for \(b_t=1/t\), with the expected value for the killed set and its complement. The test needs neither summable reciprocal moduli nor a uniform cap on the period of the envelopes. It is sufficient, not necessary.

## 4. Exact phase separation beats divisor counting

Use pairwise disjoint finite blocks of primes to form squarefree integers \(d_j\) so large that
\[
\Theta(d_j)=\sum_{r\mid d_j,r>1}\varphi(r)/r\ge j^4,\qquad d_j\ge 2j^2 .
\]
For \(j\ge2\) choose exactly \(\lfloor d_j/j^2\rfloor\) distinct residues modulo \(d_j\). For each such residue \(a\), introduce finitely many rules \(m=d_jp\) using private fresh primes \(p\) and arbitrary lifts of \(a\bmod d_j\). The private primes can be chosen to give reciprocal sum of the \(m\)'s at least one for each \(j\), by divergence of the prime reciprocal sum; all sets used before a given stage are finite. Distinct original moduli form a primitive family since every one has a private prime. The envelopes have width comparable to \(j^{-2}\).

Across different stages the projected steps are coprime; within the same stage their shared step \(d_j\) contributes to a row only for observed hits in the *same* phase. In the natural test that row is at most \((d_j-1)(X/d_j+1)/X\le2\). The harmonic row is also at most \( (1+\log(X/d_j))/H_X\) directly by the same-progression count. Both tests certify density, although the sum of width times \(\Theta(d_j)\) diverges and the original reciprocal sum diverges. This example separates the actual row test from its crude divisor majorant, not from every other known grouping method.

Small exact hostile check: with steps \(6,10\), witness hits \(6,10\) give centered Gram \([[5,1],[1,9]]\); moving the second hit and its phase to \(11\) gives \([[5,-1],[-1,9]]\). The unlabelled step data and both diagonal charges are identical. Dropping the phase changes the test even before any limiting argument.

**Next obligation.** Find a mechanism that suppresses the harmonic mass of high rows for late first hits *without assuming* an a priori witness envelope. One concrete intermediate task is to control the primitive part of (3) in coherent stages when all nontrivial compatible divisors lie in a narrow size band. Equation (2) identifies what a counterexample to a small-envelope approximation would have to amplify, not why it cannot do so.
