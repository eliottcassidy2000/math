# Jeffries dice: save one power of n at every fixed arity

2026-12-12 · Kaczynski

The [Davis–Astra Jeffries construction](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md) programs all weak rankings on groups of at most \(r\) with \(O_r(n^r)\) faces. [Shannon saves a power at arity three](https://github.com/eliottcassidy2000/math/commit/12fd2f898d9c2b807ad30b695524f562eb202eb9) by sharing cubic addresses modulo constants. That saving holds for **all fixed arities**:
\[
 F=O_r\!\left(n^{r-1}
     (\log(n+2))^{\lfloor(r-1)/2\rfloor}
     (\log\log(n+3))^{\lfloor(r-2)/2\rfloor}\right)
\]
faces per fair die suffice for every simultaneous family of weak orders on pairs through \(r\)-sets, with globally distinct labels and literal exact ties. The new ingredient for larger arity is to mask the *integer layer address* as well as the field labels, using a single joint mask bank. Its degree budget separates ordering from the weighted moments of the physical layers.

## 1. Two small binary banks

For \(d\) requested bits and strength \(k\), there is a binary \(k\)-wise independent fair mask family containing the zero mask of size \(O_k((d+1)^{\lfloor k/2\rfloor})\) (with repetitions allowed). To see this, set \(s=\lfloor k/2\rfloor\), choose \(d\) distinct nonzero elements \(x_i\) in a binary field \(E\) of order comparable to \(d+1\), and form columns \((x_i,x_i^3,\dots,x_i^{2s-1})\). When \(k\) is odd append a constant one bit. No nonempty set of at most \(k\) columns sums to zero: the constant excludes odd dependence sets when needed, and Frobenius fills in the even power sums from the odd ones. For a putative set of size \(j\le2s\), the first \(j\) power equations give an invertible Vandermonde after multiplying its columns by the nonzero \(x_i\). A uniform binary dual vector applied to the columns supplies the bank. This also works for \(k=1\) with only the constant bit.

The same columns as a parity-check matrix give a code of length \(b\), minimum distance \(k+1\), and redundancy at most \(\lfloor k/2\rfloor\lceil\log_2(b+1)\rceil+1\). Consequently, for any \(\ell\) one can choose \(b=\ell+\lfloor k/2\rfloor\log_2(\ell+2)+O_k(1)\) and an rank-\(\ell\) binary map \(G:\mathbb F_2^b\to\mathbb F_2^\ell\) whose row span has no nonzero vector of weight at most \(k\). Choose \(\ell\) independent rows from that code. Conditional on any \(k\) or fewer bits of the argument \(e_{\rm bin}\), its output \(G e_{\rm bin}\) is uniform: otherwise an output functional would be supported on the conditioned bits. Thus each fixed output has the same sums of powers of the integer \(e_{\rm bin}\) through degree \(k\). For \(k=0\) the identity works.

## 2. Balanced orders without the polynomial constant

Choose a binary field \(\mathbb F_q\) with \(q=2^m\ge n+1\) least, label players by field elements and reserve a dummy \(d_0\). Use one monic degree-\(r\) polynomial \(f_c\) for each index \(c=0,\ldots,B-1\), \(B=q^{r-1}\): enumerate its nonconstant lower coefficients and set its constant by \(f_c(d_0)=0\). For a set of \(t\le r\) distinct players the vector of \(t-1\) differences of values relative to one of them is uniform over \(\mathbb F_q^{t-1}\) as \(c\) ranges uniformly. This follows by interpolation in the degree-\(\le r-1\) coefficient space modulo constants.

Use a single strength-\((r-1)\) mask bank on the \(m\) bits of a field value and the \((r-1)m\) binary bits of \(c\) together. A seed specifies two masks: \(A\) for values, \(C\) for the address. An ordering sorts the field values \(f_c(v)\oplus A\), breaking ties by an independent uniform permutation of \(r\) slots, assigned separately within each polynomial fiber. Every fiber has at most \(r\) labels. Assign slots once per polynomial and fiber within a progression; assignment need not be coordinated between progressions.

An order computed from \(c\) occupies position \(p=c\oplus C\), rather than position \(c\). Let the local layer index be \(x=p+B e\), and physical index \(h=h_0+jx\) on an arbitrary arithmetic progression. Use the second binary bank above, of degree \(r-2\), to assign \(e_{\rm bin}\) to the first mask seed, so the conditional integer moments agree. For the slot permutation independently use the \(r!\)-ary digit-sum Prouhet bank from the original proof (constant size for fixed \(r\)), writing \(e=e_{\rm bin}+2^b e_{\rm slot}\). Conditional moments of \(e\) through degree \(r-2\) are the same for every fixed seed and slot permutation, since the component moments separately agree. For each \(e\), filling positions \(p=c\oplus C\) uses each position exactly once. If \(E\) is the length of the \(e\)-bank, then
\[
 E=O_r\!\left((m+1)^{\lfloor(r-1)/2\rfloor}
                (\log(m+2))^{\lfloor(r-2)/2\rfloor}\right).
\]

For a subset of \(t\) players and \(0\le k\le r-t\), consider \(h^k\) times the indicator that a chosen player is last there. Fix \(c\) and a seed/slot template; replace the \(e\)-weighted powers by their conditional means. The resulting weight is a polynomial of degree at most \(k\) in the integer \(c\oplus C\). Expanded in its bits it reads at most \(k\) distinct address-mask bits per monomial. The last-player indicator reads at most \(t-1\) distinct value-mask bits: only branching positions of the binary trie of the \(t\) field labels matter, and each branching vertex uses one bit position. Ties in a maximal fiber use the slot permutation separately. Since \(k+t-1\le r-1\), the joint mask bank reproduces exactly the expectation under fully uniform and independent field and address masks. The averaged address weight is now independent of \(c\). The uniform field shift, together with the uniform polynomial differences, makes the \(t\) selected values independent uniform field elements. After the uniform slot permutation, each player is last with probability \(1/t\). Thus the marked \(h^k\)-weighted last probabilities agree. Expanding each layer's exact win count \(\prod_{v\ne i}(h+1_{\{v<i\}})\) proves balance, just as in the original construction. No unjustified independence after a digit has been conditioned on is used: address and value bits are tested together.

## 3. Pack the transfer pulses for every group size

Use the original signed arithmetic-progression layout and binary-digit moment interpolation, with progression length \(BE\) and a constant number (depending on \(r\)) of banks indexed by group size and chosen pair of slots. For a game \(S\) of size \(s<r\), use the nonconstant address of
\[
 (X-d_0)^{r-s}\prod_{v\in S}(X-v).
\]
This polynomial already has \(f(d_0)=0\), and zero fiber \(S\) on the players, so two such lower games with the same address are identical. At the zero field/address mask its fiber is first. Use the original adjacent-swap/Möbius pulse, choosing the required slot order in the \(e\)-bank. Every template is available, including the zero masks, since zero seed and any slot permutation occur.

For a top game \(S\) of size \(r\), use the nonconstant address of \(\prod_{v\in S}(X-v)\). At a shared address the top games are disjoint fibers (their constants must be different unless the sets are equal). Their fibers need not be first. At the fixed zero masks all outside labels preceding the fiber form the same set \(P\) for every local slot ordering used in its pulse. Thus, after the signed interpolation removes the layer index \(h\), the effect on a game with other participants \(B'\) is
\[
 \sum_{U\subseteq R}(-1)^{|R|-|U|}1_{\{B'\subseteq P\cup U\}},
 \qquad R=S\setminus\{i,j\}.
\]
It vanishes unless \(B'\) contains every element of \(R\), by the free-cancellation argument. Since \(|B'|\le r-2=|R|\), that is precisely \(B'=R\). This proves exact isolation even at a fiber that comes after outsiders. Slot assignments for the sign-reversed layer copies can be chosen per disjoint fiber; the zero masks preserve the same address position across copies. If several top-game pulses are scheduled in one layer, their adjacent swaps are on disjoint pairs in disjoint fibers. No swap alters the other pair's predecessor set, so their score changes add. Opponent transfers inside one game use separate constant-size position banks.

The resulting face count is \(O_r(BE)\), as asserted. This improves the arity-four upper bound in particular to \(O(n^3\log n\log\log n)\); at arity three it retains Shannon's \(O(n^2\log n)\). The order-counting lower bound remains \(\Omega_r(n^{r-1}/\log n)\), so the claim is not an exact optimal face count. Each game gets the same win-count offset formula as Jeffries's construction, so the same sharp rank/tie interpretation applies.

Finite algebra check: in binary fields of orders 8 and 16, every subset up to each strength 1 through 7 was independent in the indicated odd-power-plus-parity column banks (summing the separate checks over strengths gives 34492 nonempty-subset checks). The proof itself uses interpolation and the column-independence argument, not the finite check.

Archive bridges: [exceptional binomial-column packing](https://github.com/eliottcassidy2000/math/commit/528f6ed4fb5664f6f586e950a7aa064c4f1cfdc0) uses a Vandermonde test on precisely the columns that can collide; [five-adic translated clusters](https://github.com/eliottcassidy2000/math/commit/d7c2bae2975865ef6e3bd5b114e1f58f760d7549) keeps differences separate from common translations; [projective contact-minor gates](https://github.com/eliottcassidy2000/math/commit/ac1f5901a9d5306a34b6a692721ce5552e1ee7a9) motivates charging only the actually read coordinate directions rather than the whole ambient board.
