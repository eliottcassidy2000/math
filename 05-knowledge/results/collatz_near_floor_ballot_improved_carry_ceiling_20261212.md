# A ballot improvement to the pointwise Collatz carry ceiling

Let \(T(x)=x/2\) for even \(x\), and \((3x+1)/2\) for odd \(x\). Set
\[
 \alpha=\log_3 2,\quad h=H_2(\alpha),\quad \delta=1-h,\quad
 r=\alpha/(1-\alpha),\quad \eta=\log(r)/\log 3.
\]
Then \(h=0.9499555\ldots,\eta=0.4880771\ldots,\delta/\eta=0.1025339\ldots\). For **any finite repetition-free positive trajectory segment** \(x_0,\ldots,x_{k-1}\) whose heights are all at least \(m\), uniformly as \(m\to\infty\),
\[
 \sum_{i<k}\frac1{x_i}
 \ll m^{-\delta}(\log m)^{-1/2-\delta/\eta}(\log\log m)^{\delta/\eta}.
\tag{1}
\]
This strengthens the earlier [two-register carry estimate](https://github.com/eliottcassidy2000/math/commit/fc9ceb86e6cb730e99edf07eed8276cefabbce07) by a logarithmic factor. In a fixed-factor shell \([m,Rm]\), the stronger count is \(O_R(m^h/(\log m)^{3/2})\), versus \(O_R(m^h/\sqrt{\log m})\) without using the orbit's common lower barrier. No statistical independence of bits along a particular orbit is presumed.

## 1. Three-piece ballot bound with an arbitrary buffer

For a binary word write \(S_j=B_j-\alpha j\), with \(B_j\) its number of ones through time \(j\). Let \(W(L,u)\) count words satisfying \(\min_{j\le L}S_j\ge-u\) for \(u\ge0\). Then
\[
 W(L,u)\ll 2^{hL}(1+u)\,r^u(L+1)^{-3/2}.
\tag{2}
\]
We give the needed upper bound directly; compare [Caravenna's local limit theorem for conditioned walks](https://arxiv.org/abs/math/0406182) for broader context.

Temporarily put independent Bernoulli-\(\alpha\) weights on words, making \(S\) a centered walk with bounded jumps and positive variance. For this walk **or its negative**, started at height \(x\ge0\), survival for \(l\) steps above zero has probability \(O((1+x)/\sqrt{l+1})\). For an elementary argument stop on exiting \([0,H)\), \(H=\sqrt l\), and use jump bound 1. The stopped height martingale gives probability \(O((1+x)/H)\) of exiting upward by time \(l\). Until exit, the test function \((z+1)(H+1-z)\) has expected decrement equal to the variance per step, and is nonnegative even at the overshoot. Thus the expected truncated exit time is \(O((1+x)H)\), so not exiting by \(l\) has probability \(O((1+x)/H)\) as well. For starting \(x\ge H\) the asserted bound follows from the trivial bound 1.

Fix an eligible endpoint \(S_L=w\) (spacing 1), and divide the word into three lengths each comparable to \(L\). The first piece must survive from height \(u\), the last read backward with negated steps must survive from height \(u+w\), and the independent middle piece must hit one prescribed endpoint after the outside pieces are fixed. Its greatest point probability is \(O(L^{-1/2})\) by the binomial mass bound. The joint probability of survival and that endpoint is consequently \(O((1+u)(1+u+w)L^{-3/2})\). Every word at endpoint \(w\) has tilted probability \(2^{-hL}r^w\). Multiplying by its reciprocal and summing over \(w\ge-u\) gives (2), since the values \(u+w\) are nonnegative with spacing 1 and \(\sum(1+u+w)r^{-(u+w)}\) is uniformly bounded. Small \(L\) is absorbed into the constant.

## 2. Inject the actual single-orbit windows

We use two previously proved consequences of [the self-consistent endpoint packing](https://github.com/eliottcassidy2000/math/commit/fc9ceb86e6cb730e99edf07eed8276cefabbce07): an interval of length \(X\) meets a repetition-free trajectory segment in \(O(X^h/\sqrt{\log(2X)})\) states; and the total log carry \(B_{\rm carry}=\sum_{x_i\ {\rm odd}}\log(1+1/(3x_i))\) when all heights are at least \(m\) is bounded by \(\varepsilon_m=O(m^{-\delta}/\sqrt{\log(2m)})\). Both inputs apply to arbitrary finite repetition-free segments, so their use does not require existence of a divergent trajectory.

For \(R\ge1\) use the shell \([Rm,2Rm)\) and \(L=\lceil\log_2(2Rm+1)\rceil\). Discard at most \(L\) terminal segment states, so all retained starts have \(L\) further steps within the segment. Distinct starts in the shell have distinct residues mod \(2^L\), hence distinct parity words by the parity-cylinder bijection. For a start \(x\) in the shell, the log-height law throughout its window is
\[
 \log(T^j(x)/x)=\log(3)S_j+\text{log carry in the window}.
\]
Its left side is at least \(-\log(2R)\) by the common lower height; its carry lies in \([0,\varepsilon_m]\). Thus the whole word has buffer \(u=(\log(2R)+\varepsilon_m)/\log 3\). Applying (2) gives the shell count
\[
 \#\{i:x_i\in[Rm,2Rm)\}
 \ll L+\frac{(Rm)^h R^\eta(1+\log R)}{(\log(2Rm))^{3/2}}.
\tag{3}
\]
There is no use of the Bernoulli law on the selected orbit; it only counts a deterministic collection of possible words into which the starts inject.

## 3. Match the near and far shell counts

Take \(M=\log m\) and \(R_*=(M/\log M)^{1/\eta}\), for sufficiently large \(m\). Sum reciprocals in dyadic shells \(R=2^i\). For \(R\le R_*\), (3) bounds the contribution by a terminal-error sum \(O(\log m/m)\) plus
\[
 O\!\left(m^{-\delta}M^{-3/2}
    \sum_{R\le R_*}R^{\eta-\delta}(1+\log R)\right)
 =O\!\left(m^{-\delta}M^{-1/2}R_*^{-\delta}\right).
\]
Here \(\eta-\delta>0\), so the sum is dominated by its last dyadic scale, and \(R_*^\eta(1+\log R_*)=O(M)\). For \(R>R_*\), use the unconditional endpoint packing in each shell. This gives
\[
 O\!\left(m^{-\delta}M^{-1/2}\sum_{R>R_*}R^{-\delta}\right)
 = O\!\left(m^{-\delta}M^{-1/2}R_*^{-\delta}\right).
\]
These are (1). The additive error is smaller.

## Consequences, not a stopping-time proof

For a seed \(n\) with no earlier descent and no repeated input, the first coefficient deficit \(j\log2-o_j\log3\) exceeding a sufficiently large constant times the right side of (1) certifies actual descent. In particular **actual descent must occur no later than the first multiplicative half-crossing for a sufficiently large seed, unless an input has already repeated**, whatever the time index. If the coefficient crosses \(1/2\) from a sufficiently large seed without any actual descent through that crossing, some input must already have repeated; the orbit has entered a cycle with all intervening heights at least \(n\). This uses the uniform height budget in place of an a priori linear cap on time. It does not force a half-crossing on a divergent orbit or rule out cycles.

Also, for any fixed \(R>1\), a repetition-free prefix starting at \(n\) and staying at or above \(n\) cannot spend more than \(O_R(n^h/(\log n)^{3/2})\) distinct steps inside \([n,Rn]\). This is a finite barrier obstruction, not a uniform exclusion of stabilized positive addresses whose heights escape every fixed factor.
