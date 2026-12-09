# Recover the prime-area sign from a residue bit: exact overlap and no-wrap descent

**PROVED (equivalences, not an independent RH proof).** A raw moving-modulus sign bit at integer sites characterizes RH. A different one-bit Boolean read at the sparse quartic sites \(j^4\) also characterizes RH; that read accepts a short, fixed-width fraction of each residue circle. The new step is that no nonzero integer sheet can survive both the finite-difference constraint and the matching across adjacent base-four moduli. No zero data or asymptotic distribution in residue classes are used in that step. This is a model of the overlap data an absolute comparison would need, not an absolute shtuka.

Builds on [the all-depth hidden dyadic bit](absolute_dyadic_completion_moore_half_rails_20261209.md), [integer/half-integer prime-area sampling](rh_quartic_sampling_hinge_matrix_20261208.md), [the weighted-to-unweighted comparison](rh_mobius_quartic_prime_area_20261208/README.md), [the 24/25 corrected sign](rh_24_25_correction_and_prime_gap_debt_20261209/README.md), [physical blue-loop carry](blue_loop_digit_carries_20261209/README.md), and [one-bit lookahead for an actual Collatz residue path](collatz12_rh_tournament_proof_architecture_20261130/README.md).

## 1. The two comparison charts and the exact integer statistic

Normalize \(\operatorname{Li}_2(t)=\int_2^tdu/\log u\). At integer \(n\ge2\) use
\[
 U(n)=\sum_{p\le n}(n-p)=n\pi(n)-\sum_{p\le n}p,\qquad
 V(n)=\int_2^n\frac{n-u}{\log u}\,du .
\]
Thus \(U(n)-V(n)=\int_2^n(\pi(t)-\operatorname{Li}_2(t))\,dt\). Don't ask an exact program to decide whether the real \(V(n)\) is an integer. Instead compute a rational \(W(n)\) with \(0\le W(n)-V(n)<1/4\) and use
\[
 D(n)=\lfloor W(n)\rfloor-U(n)\in\mathbb Z.
\]
This is deterministic if one fixes a rational Riemann-sum schedule and enclosure algorithm. For example \((n-u)/\log u\) is decreasing and positive on \(2\le u\le n\); rational enclosures of logs plus finer partitions give upper and lower sums with arbitrarily small gap. The statistic satisfies \(|D-(V-U)|\le1\), is nonnegative if \(V-U\ge0\), and \(D\ge0\) implies \(V-U>-1/4\). The last, asymmetric rounding bound is the one used for the converse.

The arithmetic chart at modulus \(M\) needs only mass \(\pi(n)\bmod M\) and first moment \(\sum_{p\le n}p\bmod M\). The smooth chart provides \(\lfloor W(n)\rfloor\bmod M\) in the same frame. The modular **difference** must be taken before the Boolean read; separate sign bits of the two residues would not suffice. Computing a report does not require evaluating \(\log p\), finding any zeta zeros, or recovering the entire signed discrepancy.

## 2. A literal single binary digit at integer sites

Let \(M_n\) be the least power of 4 at least \(2^{20}n^{3/2}\) (use integer comparisons of squares). Let \(r_n\in[0,M_n)\) be the least residue of \(D(n)\). Then
\[
 \mathrm{RH}\quad\Longleftrightarrow\quad
 \text{the highest bit of }r_n\text{ is }0\text{ for every sufficiently large integer }n.
\]
On RH, \(0\le V(n)-U(n)=O(n^{3/2}/\log n)\) eventually, from the integrated explicit formula and its weighted-to-unweighted transfer linked above. The analytic sign is also [Johnston's integrated \(\pi-\mathrm{li}\) theorem](https://arxiv.org/abs/2201.06184); changing the normalization of \(\mathrm{li}\) adds only \(O(n)\), below the negative margin in the transfer. Consequently \(D(n)\) itself lies in \([0,M_n/2)\) eventually.

For the other direction suppose the bit is eventually zero, and write \(D(n)=q_nM_n+r_n\). The two derivatives \(\operatorname{Li}_2(n),\pi(n)\) are each \(O(n)\) by elementary counting, so \(|D(n+1)-D(n)|=O(n)\), unconditionally. At fixed modulus this is eventually less than the gap \(M_n/2\) between admissible bands, hence \(q_n\) is constant until the next switch. At a modulus switch from \(M\) to \(4M\) the change in \(D\) is \(<M/8\) in absolute value. Since the old residue is in \([0,M/2)\) and the new one in \([0,2M)\), the integer \(4q_{\rm new}-q_{\rm old}\) is in \((-2-1/8,1/2+1/8)\): it is \(-2,-1\) or 0. In particular \(|q_{\rm new}|\le(|q_{\rm old}|+2)/4<|q_{\rm old}|\) whenever \(q_{\rm old}\ne0\). Once 0 it stays 0. All sufficiently late values are therefore actual nonnegative small integers, not large negative aliases. Extending from integer sites by the same \(O(n)\) change gives \(U-V\le O(X)\). Johnston's off-line oscillation argument, or the linked Mellin converse, excludes this bound if an off-line zero exists.

## 3. At the quartic mesh the missing sheet is an affine jet

Here is the general discrete overlap law. Let \(D_j\) be integers on a tail of consecutive indices, with moduli \(M_j\) powers of one integer base, tending to infinity. In every window \(j,\ldots,j+s\), require that every modulus divide the largest, the largest be at most \(L\) times the smallest \(m_j\), and
\[
 |\Delta^s D_j|\le\delta m_j.
\]
For example consecutive powers of one prime automatically give the divisibility. If the least residues all lie in \(0\le r_j<\alpha M_j\) eventually and
\[
 \delta+2^{s-1}L\alpha<1,
\]
then \(D_j=r_j\) eventually. To prove this, put \(Q_j=D_j-r_j\). In a whole window, \(\Delta^s Q_j\) is divisible by the *same* smallest chart modulus \(m_j\). Positive and negative binomial coefficients each have total \(2^{s-1}\), hence \(|\Delta^s r_j|<2^{s-1}L\alpha m_j\); the only possible divisible value is zero. Consequently \(Q_j\) is an integer-valued polynomial sequence of degree at most \(s-1\) on the tail. Its highest difference is constant and divisible by \(m_j\) for arbitrarily large moduli, so is zero. Descend through the differences to get \(Q_j=0\). Thus the bound says **which jets can agree over a modulus overlap** rather than assuming a pointwise bound on the true lifts. A fixed modulus would leave all such polynomial sheets untouched (e.g. \(Q_j=M j\) for \(s=2\)); overlaps with arbitrarily deep moduli are essential.

Apply the law at \(X_j=j^4\). Put \(D_j=D(X_j)\) and let \(M_j\) be the smallest power of 4 at least \(2^{20}j^6\). Define the reported bit by
\[
 b_j=1\quad\Longleftrightarrow\quad 0\le (D_j\bmod M_j)<M_j/16 .
\]
This is one Boolean output, **not** the claim that a single individual binary digit computes the sparse reader; it is the NOR of four high bits. Then
\[
                         \mathrm{RH}\quad\Longleftrightarrow\quad b_j=1
                         \text{ for every sufficiently large }j.
\]
Forward again uses the integrated sign and \(O(X^{3/2}/\log X)\) on RH. For the converse the curvature guard is entirely unconditional. For \(F=V-U\), \(|F'(x)|\le3x\) for \(x\ge2\) and its total derivative variation on an interval of length \(h\) is at most \(3(h+1)\): count at most \(h+1\) prime jumps, and use \(\operatorname{Li}_2'(x)\le1/\log2\) for the smooth part. At the centered site \(k^4\) the neighboring gaps \(h_\pm\) are at most \(15k^3\), and \(h_+-h_-=12k^2+2\). Subtracting the common one-sided first derivative gives
\[
 |F((k+1)^4)-2F(k^4)+F((k-1)^4)|
 \le 3k^4(12k^2+2)+3\sum_{\pm}h_\pm(h_\pm+1).
\]
Counting end atoms in the right-side variation and taking a consistent right derivative gives the same bound at a prime knot. Rounding adds at most 4, so \(|\Delta^2 D_j|<4000j^6\) for all sufficiently large \(j\) (use \(k=j+1\)). The largest-to-smallest modulus ratio in a three-knot window is at most 4 eventually since \(((j+2)/j)^6\to1\). Take \(s=2,L=4,\alpha=\delta=1/16\). Then the overlap law lifts all sufficiently late accepted residues to \(D_j\) itself.

For completeness, between successive quartic sites \(a,b\), the positive jumps of \((U-V)''\) cannot create a hump above its chord. The smooth negative curvature has absolute value at most \(1/\log a\). The upper discrepancy everywhere is therefore bounded by \(1/4+(b-a)^2/(8\log a)=O(X^{3/2}/\log X)\). This is the earlier quartic sampling argument, now fed only by modular Boolean reports. If there is a zero off the line, [Johnston, Lemma 2.8 and the proof of Theorem 1.1](https://arxiv.org/html/2201.06184#S3) give positive oscillations of order \(X^\kappa\) for some \(\kappa>3/2\): the integrated prime-power counting version has them, and removing higher powers changes it by \(O(X^{3/2})\). That contradicts the bound. This proof distinguishes quartic sites \(j^4\) from exponentially spaced sites \(4^j\), to which the overlap and interpolation bounds have not been transferred.

## 4. What this suggests for the absolute comparison

At the finite level the raw prime chart can be assembled by marked triangular transports. For an interval \((x,y]\), let \(c=\#\{x<p\le y\}\) and \(a=\sum_{x<p\le y}(y-p)\). Then
\[
 (\pi(y),U(y))=(\pi(x)+c,\ U(x)+(y-x)\pi(x)+a).
\]
Thus the degree-one jet is a genuine two-coordinate correspondence. Gluing two intervals composes these affine triangular maps with the shared count still marked. The smooth reference has the identical rule with count increment \(\int_x^ydu/\log u\) and first moment increment \(\int_x^y(y-u)\,du/\log u\); do not round operating increments separately, only the endpoint reference as above. The lattice of invisible lifts is constant on the dense chart, affine on the quartic chart, and the modulus overlap kills that entire jet in both cases. This is the global analogue, in one explicit scalar test, of recovering the bit missed by the two endpoint lattice reductions.

What a candidate absolute shtuka would still need to supply is a common integral correspondence for the prime and reference charts, with an intrinsic bound that makes the appropriate residue report pass. The exact gluing argument replaces a full signed cancellation estimate by a precisely specified discrete test, but does **not** force the prime residues into the accepted interval. Nor does a positive result for one lattice model identify its Frobenius with prime transport. The one-bit output is an equivalent decision criterion, not an information-theoretic compression of the prime list or a claim of an efficient algorithm to compute the bit.
