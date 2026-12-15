# Signed odd-prime moment charts: one opposite slot saves p, and balance halves the leading width

[Shannon's unsigned full-residue chart](https://github.com/eliottcassidy2000/math/blob/ba7b65bf5ea30c0939d62e6f6aa254b853bc3f13/research/roth_odd_prime_power_sum_full_residue_marked_chart_20261215.md) for the first p moments over \(\mathbb Z_p\), p odd, needs \(p^2+1\) inputs uniformly with one mark in each residue. Here signs are prescribed before the target. If exactly **one** sign is opposite, the sharp uniform full-residue width is
\[
p(p-1)+1.
\]
More generally the sharp leading width of **balanced** signs is \(p^2/2+O(p)\). The first assertion concerns full-residue charts only; its lower bound does not apply to unmarked packets. The lower bound on the leading balanced width does apply without marking.

## The local lift is unchanged by signs

The first \(p-1\) normalized changes at a marked residue r are divided by p, the last by \(p^2\). The reduced Jacobian is Shannon's Vandermonde with the sign multiplying each column by a unit. Thus the only work is to find a full-residue signed seed for the pinned low-order label.

The first \(p-1\) moments pin the signed net count at each nonzero residue \(r\) modulo p. Write its representative as \(\alpha_r\in[1,p]\) and put \(A=\sum\alpha_r\). Starting with these positive counts, let \(p\delta\bmod p^2\) be the remaining discrepancy in the top read (target minus seed). Adding p positive entries at residue \(\delta\), or p negative entries at residue \(-\delta\), makes this exact; if \(\delta=0\) no addition is needed. A zero entry can occupy a marked slot without changing the label.

## One negative slot: exact

Put \(N_*=p(p-1)+1\), so the positive budget is \(p(p-1)\). For \(\delta=0\), use the negative slot at zero. For \(\delta\ne0\) and deficit \(p(p-1)-A\ge p\), still use that negative zero and add the ordinary positive correction. Otherwise write \(r=-\delta\).
- If \(\alpha_r\ge p-1\), put the negative slot at r and change its positive count from \(\alpha_r\) to \(\alpha_r+1-p\). This leaves the residue occupied even if the positive count becomes zero, and subtracts \(p r^p\equiv-pr=p\delta\bmod p^2\). Add a positive zero mark; the positive budget is respected.
- If \(\alpha_r\le p-2\), the deficit is at least two. Some \(s\ne r\) has \(\alpha_s\ge p-1\): otherwise the deficit would be at least \(2(p-1)\ge p\). Perform the same swap at s and add p positive entries at residue \(\delta+s\), which is nonzero. The net positive count increases by one after these changes, plus one for the zero mark, so again it fits.

For the matching full-residue lower bound, ask for the all-zero label with total width at most \(p(p-1)\). Every nonzero signed net count is then a multiple of p. If the negative is at zero, at least p positive entries are necessary in *every* nonzero residue already. If it is at a nonzero residue r, the smallest positive packet has p entries at every other nonzero residue, one positive at r to cancel the negative, and a zero mark. That costs \(p(p-2)+2\) positives. The positive budget is at most \(p(p-1)-1\), so there is no room even for one extra p-block. Its top read is necessarily \(p\sum_{s\in\mathbb F_p^\times\setminus\{r\}}s^p\equiv-pr\ne0\bmod p^2\). Thus no marked seed fits.

## Balanced signs: explicit bound and asymptotically matching obstruction

Let q be the number of pinned zero residues among the \(p-1\) nonzero sites (where \(\alpha_r=p\)). Occupy those by one positive and one negative each. Elsewhere choose positive \(\alpha_r\) or negative \(p-\alpha_r\). Fractionally choosing the positive side with weight \(x_r=(p-\alpha_r)/p\) balances both loads at
\[
\mu=\sum_{\alpha_r<p}\alpha_r(p-\alpha_r)/p.
\]
Put \(k=\lceil\sum x_r\rceil\) and choose the k smallest \(\alpha_r\) for the positive side. To bound its load, fill the fractional choice up to k (cost at most \((p-1)(k-\sum x_r)\)); choosing the cheapest k cannot cost more. The negative load differs from the positive load by \(p(\sum x_r-k)\), and is therefore at most \(\mu\). After adding q to both sides, correct the top read by at most p negative entries and add a positive zero mark. Thus both prescribed sign sides need only
\[
\left\lceil (p-1)\max\{1,(p^2-1)/(4p)\}\right\rceil+p
\]
slots. Indeed \(\mu+q\) is bounded by the pre-ceiling term. Pad unused slots with zeros of their assigned signs.

For the lower bound, pin every nonzero net count to \((p-1)/2\bmod p\). Every representative, regardless of sign assignment or whether it is marked, needs at least \((p-1)/2\) inputs there. Thus total width is at least \((p-1)^2/2\), giving the sharp leading term under balance.

[Independent replay](../experiments/signed-odd-prime-moment-width.js) constructs both signed seed families at all 3,152 low-order labels for p=3 and 5. The proof is analytic for all odd primes. Together with the [signed dyadic fourth-moment thresholds](signed-fourth-dyadic-moment-marked-width-thresholds.md), this shows that a prescribed sign split changes the occupancy budget, not the local lifting derivative. It does not supply a single global signed comparison witness under the actual Roth caps; in particular it does not justify trading away the unsigned positivity bound at infinity.
