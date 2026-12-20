# Exact parity-kernel minimum and multiplicity for an incomplete prefix

The row-110 parity floor through 262,144 sites assumes 2,048 complete periods. With extra sites, the last incomplete period charges some phase positions more often than others. The following weighted rule computes the **minimum cost of a nonzero parity change and its exact multiplicity** for any prefix of at least one period, with any positive costs at individual raw sites. It also applies after the [aligned-block compression](https://github.com/eliottcassidy2000/math/blob/3770ed7dd75eef37b5508b4fb0dcb7ed1c6b0c81/research/euclid-gilbreath-aligned-dyadic-parity-block-fence.md).

## Exact linear-size recursion

Collapse site costs onto the period by addition. Let C_m(t) be the span of the first t Pascal monomials on 2^m phase positions, w the positive vector of costs, and a a positive integer multiplicity vector (initialize a_i=1). We count a word with multiplicity ∏_(i in its support) a_i. Let M(m,t,w,a) return the minimum cost over **nonzero** words and the total multiplicity at that cost.

* t=0 returns infinity and zero. At m=0 and t=1 return (w_0,a_0).
* Put H=2^(m−1) and split w,a into low/high halves. If t≤H the two halves of every word are identical. Recurse with t, costs w0+w1 and factors a0 a1, componentwise.
* If t>H the word is (g0,g0+g1), where g0 is arbitrary and g1∈C_(m−1)(t−H). For g1=0, a minimum nonzero word turns on exactly one pair, with cost min_i(w0_i+w1_i) and multiplicity summed from a0_i a1_i over the minimizers. For g1≠0, on each support pair put the 1 in the cheaper half. The recursion uses costs min(w0,w1); its factor is that of the cheaper position, or a0+a1 on a tie. Outside the support both positions are zero. Take the smaller minimum of the two cases and add their multiplicities if equal.

Positivity dispenses with tied extra support outside the required pairs. The high-bit code decomposition proves correctness and each level has just one recursively sized subproblem, so the number of arithmetic operations is linear in the period size. This counts phase masks, not hypothetical prime-gap realizations.

## Concrete row-110 cliff

Take raw length 262144+R, 0≤R<128, and unit site cost. The first R phase positions have weight 2049, the remaining ones weight 2048. A minimum still uses exactly two positions in one low-five-bit residue class: the unweighted kernel's weight-two words are precisely these pairs, while a word of larger support costs at least 3·2048.

If R≤95, at least one class still has two cheap positions, so the minimum remains **4096**. Its multiplicity is Σ_(r=0..31) binom(n_r,2), where n_r counts the positions ≥R in the residue class r mod 32. For example at R=1 this gives 189 minimum masks, and at R=56 it gives 48. At **R=96** the last cheap pair disappears. For 96≤R<128 the minimum is **4097**, with 3(128−R) masks. At the next full period the minimum is 4098 and its multiplicity returns to 192.

As before this fixes only the seed parity, not the integer seed or the prior wall. Fixing the earlier leading bits as well forces the raw parity word exactly.
