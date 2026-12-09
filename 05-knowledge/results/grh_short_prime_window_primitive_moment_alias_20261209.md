# GRH night session 1: exact primitive-character moments in short prime windows

**PROVED:** an explicit primitive-conductor alias formula; factorial high-moment and frequency-uniform tail bounds with a short-window conductor threshold; exact diagonal asymptotics with no hypothesis on prime distribution. **OPEN:** square-root cancellation for a specified character by this route, especially at fixed conductor. This is neither a new proof of Dirichlet GRH nor a claim about the broader Artin or automorphic cases.

Start from the [long Möbius reduction and second moment at a growing 3-power conductor](grh_dyadic_compact_mobius_reduction_20261208.md), compare the [frequency-marked energy](grh_deterministic_frequency_marked_boards_20261208/ENERGY.md), and keep the [CRT mixing obstruction](tournament_deficit_grh_crt_interaction_20261208.md) distinct from the [prime-knot energy](rh_prime_knot_gap_energy_outside_dilations_20261209.md). The positive step here acts on actual prime factors before averaging, not on an artificial set of independent phases. No zero statement, analytic prime distribution theorem, or purported proof is needed below.

## 1. The signed alias formula

Let \(P\) be a prime, \(q=P^k\) with \(k\ge2\), and average over primitive characters of conductor \(q\). Take any weighted selection of primes \(p\ne P\) in \([Y,Y+H]\), with \(1\le H\le Y\), complex coefficients \(a_p\), and \(S_\chi=\sum_p a_p\chi(p)\). For an integer \(r\ge1\) put
\[
S_\chi^r=\sum_m b_m\chi(m),\qquad
V=\sum_p|a_p|^2,\qquad D_r=\sum_m|b_m|^2.
\]
The product support lies in \([Y^r,(Y+H)^r]\). For any \(Q\mid q\) write \(E_Q=\sum_{u\bmod Q}|\sum_{m\equiv u\bmod Q} b_m|^2\). Character orthogonality and subtraction of the characters induced from \(q/P\) give the exact identity
\[
\mathbb E_{\chi\ {\rm primitive}\bmod q}|S_\chi|^{2r}
  =\frac{P E_q-E_{q/P}}{P-1}
  =\frac{1}{P-1}\sum_{u\bmod q/P}\sum_{0\le i<j<P}|B_{u,i}-B_{u,j}|^2 ,
\]
where \(B_{u,i}=\sum_{m\equiv u+i(q/P)\bmod q}b_m\). All nonunit classes vanish, as the chosen primes exclude \(P\). Thus dropping the lower-conductor block on the right of the subtraction costs at most a single factor \(P/(P-1)\); its actual size can instead be read as a coarse-to-fine variance. In particular a common load on all children is invisible to every primitive character, regardless of the load's size. This is the precise analogue of losing a common score by retaining only pairwise differences.

**Short-window gain.** Put \(L=(Y+H)^r-Y^r\le rH(Y+H)^{r-1}\). If \(L<q\), all occupied product integers are different modulo \(q\), so \(E_q=D_r\), and the primitive moment is at most \(P D_r/(P-1)\). If \(L<q/P\) then even the coarser aliases vanish and the primitive moment is exactly \(D_r\). These conditions replace an absolute cutoff of order \(Y^r\) by the actual width of the product interval. Also, in the range \(L<q\) and for nonnegative \(a_p\), \(E_{q/P}\ge D_r\) and the moment is at most \(D_r\) with no factor at all. That last improvement cannot be assumed for signed or frequency-marked coefficients: folding a class can cancel its coarse sum. In general the identities keep these phases exact.

## 2. Unique factorization gives factorial moments, not a bound for a marked outlier

For a multiplicity vector \(\nu\), with \(\sum\nu_p=r\), unique factorization gives \(b_m=(r!/\prod\nu_p!)\prod a_p^{\nu_p}\). Hence
\[
 r! V^r\max\!\left(0,1-\binom r2\,\frac{\max_p|a_p|^2}{V}\right)
 \ \le D_r\le\ r! V^r .
\]
Take \(V>0\); the zero case is trivial. The upper bound follows by bounding one copy of the multinomial coefficient by \(r!\). For the lower bound retain just tuples of distinct primes. Under the product distribution with atom weights \(|a_p|^2/V\), the chance of a repeated prime is at most \(\binom r2\max_p|a_p|^2/V\).

Consequently whenever \(L<q\),
\[
\frac{\#\{\text{primitive }\chi:|S_\chi|>e\sqrt{rV}\}}{\#\{\text{primitive }\chi\}}
   \ \le\ \frac{P}{P-1}e^{-2r}.
\]
This uses \(r!\le r^r\), works even for arbitrarily twisted prime phases, and applies in particular to the dyadic frequency-marked prime sum after localization. For a sequence of windows with \(\max |a_p|^2/V\to0\) and \(q/P>(Y+H)^r-Y^r\) eventually for every fixed \(r\), the moments of \(|S_\chi|^2/V\) converge to \(r!\), so its law converges to the mean-one exponential law (the moments determine that law, for example by its moment-generating function). This is a **radial** law and does not assert independence of prime values for one character. Mixed unbalanced moments are not controlled by the short-width argument.

## 3. A common frequency interval with only the bandwidth cost

Let \(S_\chi(t)=\sum_p a_p\chi(p)p^{-it}\), and let \(M\) be the number of supported primes. Multiply by \(Y^{it}\) without changing absolute values. Its derivative on the real \(t\)-axis has absolute size at most
\[
\log(1+H/Y)\sum_p |a_p|\le (H/Y)\sqrt{MV}.
\]
Thus a net of at most \(2+2TH\sqrt M/Y\) test points (e.g. round up the number of intervals and include both endpoints) suffices on \([-T,T]\) at additive cost \(\sqrt V\). With \(H>0\) and \(M>0\), take spacing at most \(Y/(H\sqrt M)\). The fraction of primitive characters failing
\[
\sup_{|t|\le T}|S_\chi(t)|\le(e\sqrt r+1)\sqrt V
\]
is at most \((2+2TH\sqrt M/Y)\,P e^{-2r}/(P-1)\), provided \(L<q\). For a finite bank of differently placed windows one sums the failure fractions, using each window's own conductor and bandwidth. No fixed-character uniform bound follows.

## 4. Another finite shortening near a unit residue chart

For input primes close to a multiple \(j q\), write \(p=j q+h_p\) with distinct \(1\le h_p\le R\). The twisted coefficients and the \(V\) norm are unchanged. If \(R^r<q\), the same alias upper estimate now applies to the positive offset products, and
\[
D_r^{\rm offset}\ \le\ \left(\max_{1\le n\le R^r} d_r(n)\right)V^r .
\]
Indeed at most \(d_r(n)\) ordered offset tuples can yield the same \(n\); use Cauchy–Schwarz on each product fiber. The estimate is valid far beyond the original product-width cutoff for near-multiple windows, but loses the factorial bound: the offsets need not be primes. For fixed \(r\), the elementary divisor bound gives a loss \(O_{r,\epsilon}(R^\epsilon)\), not an exponentially clean tail with \(r\) growing. A residue relabeling without this multiplicity term would incorrectly transport the unique factorization of the original prime labels.

**Next overnight target.** Establish a sharp bound on the signed coarse-to-fine product energy once \(q\le L\), using actual prime-product sparsity or a character-adapted bilinear factorization. The expensive term is the occupied \(E_q\), not the \(q/P\) subtraction. At fixed conductor increasing \(Y\) forces aliasing already before high moments; even the unaliased average by itself cannot certify a specified character. In parallel, the prime-knot route needs a pointwise or marked energy bound, not merely a replacement for the filter. These are separate proof obligations.
