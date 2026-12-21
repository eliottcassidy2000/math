# Quantitative non-dyadic run exclusion for bounded Gilbreath gates

This strengthens [Gauss's dyadic near-period theorem](https://github.com/eliottcassidy2000/math/blob/deeedc83bbdbb52ad640e0a6554de02faf79c8f9/research/gauss-gilbreath-finite-cap-dyadic-near-period-markov-gap.md) for the same certified binary lane and the same arbitrary bounded initial height tapes. The relevant cap is \(M\ge2\), and write \(R=M-2\). By the [sparse gate theorem](https://github.com/eliottcassidy2000/math/blob/ad41b15c2feb3e0c67ba2bc0dfffab3c0e4958b4/research/euclid-gilbreath-one-gate-path-polynomial-small-ball.md), a surviving tape is the XOR of at most \(R\) shifted Lucas masks \(i\mapsto{\bf1}\{k\subseteq i-u\}\), where containment is of sets of binary digits. This necessary condition is all the upper bound uses.

Let a binary periodic word have least period \(q\) with an odd factor greater than one, and put
\[
 \delta=\min_{j\ge0}\frac{1}{q}\#\{i\bmod q:w_i\ne w_{i+2^j}\}>0,
 \qquad \Lambda=\max(4,q,1+R/\delta).
\]
No surviving tape can contain a contiguous length-\(L\) piece of this word if
\[
 L\ \ge\ \Lambda\,2^{5R/(2\delta)+5}.
\]
The piece can be anywhere in the tape. For \(001\) repeated, \(\delta=2/3\): a hot tape cannot contain such a run of length \(\max(4,1+3R/2)\,2^{15R/4+5}\). In particular the logarithm of the forbidden-run cutoff is linear in the cap, up to a logarithmic term.

## The total shift budget of one Lucas mask

Fix an integer \(J\ge1\). On uniform residues modulo \(2^J\), let \(r\) be the number of required digits strictly below \(J\). Write the full mask as the product of its low- and high-digit indicators. For shift \(2^j\), \(0\le j<J\), a change in the full mask is possible only when (i) the low indicator changes, or (ii) both low indicators are one and the addition wraps modulo \(2^J\). These are residue events, even though the high indicator itself need not have period \(2^J\).

If \(b\ge j\) is the first required low digit at or above \(j\), the probability of (i) is \(2^{1-r}2^{-(b-j)}\): condition on the low mask being one, then a carry must traverse \(b-j\) unrestricted digits before it flips the required one at \(b\). The reverse direction has the same mass because addition permutes the residues. If there is no such \(b\), (i) has mass zero. Summing by successive required digits gives
\[
 \sum_{j<J}\Pr(\text{i})\le 2^{2-r}r.
\]
In case (ii), no required low digit can be at or above \(j\): the wrap would change all those ones to zeros. The probability is therefore \(2^{-r}2^{-(J-j)}\) for eligible \(j\), and the sum over \(j\) is at most \(2^{-r}\). The combined total is at most \((4r+1)2^{-r}\le5/2\), also when \(r=0\). The shift \(u\) merely translates each residue event. This averages the exact one-mask budget instead of searching for a common vacant stretch in the digit registers.

On any length-\(L\) interval, a periodic residue event of density \(d\) accounts for at most \(d(L+2^J)\) indices (one possibly incomplete period). Taking a union bound over masks and summing the counts over all the shift indices gives total disagreements at most \(5R(L+2^J)/2\). We may restrict each count to comparisons entirely inside the interval.

## Turning the budget into an interior-run bound

In a length-\(L\) piece of the specified periodic word, the \(j\)-th shift contributes at least \(\delta(L-2^j-q)\) disagreements. When \(L\ge2\Lambda\), take \(J=\lfloor\log_2(L/\Lambda)\rfloor\). Sum over \(j<J\) and divide by \(\delta L\):
\[
 J \le \frac{5R}{2\delta}
 +\left(1+\frac{5R}{2\delta}\right)\frac{2^J}{L}
 +\frac{Jq}{L}
 \le \frac{5R}{2\delta}+\frac72 .
\]
Then \(L<\Lambda 2^{J+1}\) proves the stated bound. If \(L<2\Lambda\) it is automatic. In the [explicit order-two source](https://github.com/eliottcassidy2000/math/blob/09dd03dadcc200f6c10b7d6569d4eb938aef6394/research/weil-gilbreath-order-two-markov-forbidden-optimal-cycle.md) with preferred probability \(p>1/2\), a run following preferred edges enters the 001 loop after at most one edge. Thus, for \(B=\lceil\max(4,1+3R/2)2^{15R/4+5}\rceil+2\), each complete block of \(B\) transitions of a hot-admitting tape spends at least one nonpreferred edge. The polynomial tape count gives the quantitative rate upper bound \(p((1-p)/p)^{1/B}\). The exact cap-three answer in the cited note is much stronger at that cap.

## A tighter lower witness for the same source

The [periodic-spike inverse-rate construction](https://github.com/eliottcassidy2000/math/blob/26fff304a6f856c9193d78909fc285fc0174f849/research/gauss-gilbreath-markov-cap-relaxes-at-inverse-rate.md) paid at most \(P\) for the Newton column of a maximizing-cycle prefix. Here repeat the first \(P=2^b\ge2\) symbols of \(010010\ldots\). Its Newton column follows the infinite triplet tape for the first \(P\) reads, then vanishes because the actual tape is \(P\)-periodic. The left reads are an initial 0 followed by repetitions of \(101\): the three XOR rows after time zero cycle with this left column. Hence the exact boundary charge is \(\lfloor2P/3\rfloor\). This follows also by direct counting for \(P=1,2\bmod3\). The two wrap triples have exactly one nonpreferred member: \(000\) if \(P=1\bmod3\), \(101\) if \(P=2\bmod3\). All non-wrap triples are preferred. Therefore whenever \(M\ge2+\lfloor2P/3\rfloor\) the deterministic spike witness gives the lower rate
\[
 p\,((1-p)/p)^{1/P},
\]
for each dyadic \(P\ge2\) that fits that cap. The new upper and lower bounds do not settle the sharp cap-growth power; the former gives an exponentially small guaranteed gap and the latter an inverse-cap upper bound on the gap.

The relevant archive distinctions are the [Pascal-address nesting test](https://github.com/eliottcassidy2000/math/blob/30bde7b662ea48e2a82f22d33428e51f5e8d832f/research/euclid-gilbreath-multiple-gate-nesting-and-sharp-polynomial.md) versus actual survival, the [one-gate exact height-lift witness](https://github.com/eliottcassidy2000/math/blob/b3d23e126d22e6d66fe9110da0b12a05cffb654e/research/gilbreath-cap-three-exact-hot-lift-count-all-lengths.md) versus the whole sparse bank, and the [ambient versus admissible clock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/78b98a55205adc51eff95b11db1784ba8de30aa3/abstract-concepts/ambient-clock-versus-admissible-pascal-clock.md). None claims a certified lane or an order-two distribution for consecutive prime gaps.
