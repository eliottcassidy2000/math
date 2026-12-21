# Full secants with arbitrary shared lies: exact honest cost and a narrow worst-case interval

Use [the five-path integer-secant dictionary](https://github.com/eliottcassidy2000/math/blob/d8b4aa47169d608d70faf64865eaa893dec3d6dc/research/erdos-gilbreath-five-way-repeated-secants-all-faults.md) at \(N\) independent sites. Queries are local to one site, the full integer value is read, and repeats are allowed with independently faulty reports. At most \(t\) reports are false in total. In particular this is not the permanent bad-endpoint model. Write \(g(d)=\lceil 3d/2\rceil\) and \(h=g(t+1)\).

* The optimal worst **honest** transcript length, among strategies that correct \(t\) lies, is exactly \(Nh\).
* The optimal **honest uniform mean** is \(N(3(t+1)+2h)/5\).
* The exact fixed cost with lies is \(N(3t+2)\). For adaptive worst-case cost \(L\), when \(t\ge1\),
\[
Nh+t\ \le L\ \le (N-1)h+3t+2 .
\]
The additive uncertainty is only \(\lfloor(t+1)/2\rfloor\), independent of \(N\). For \(t=1\), [the exact all-\(N\) result](https://github.com/eliottcassidy2000/math/blob/82996ec9c3c256f3cfebde68c4f14762caf88a05/research/erdos-gilbreath-five-way-secant-product-all-N.md) attains the upper end.

## Exact honest lower and upper bounds

Use source tape labels \(0,1,2,3,4\). On an honest transcript any rival must disagree on at least \(t+1\) reports, even if the adaptive strategy would take another route on other answers. This gives at least \(t+1\) local reads for each of tapes 1, 2, 3. For tape 0, compare to the three rivals 1, 3, 4. Every permitted query puts at least one of those three in 0's class, so a read increases the sum of the three differences by at most two. Thus at least \(h\) reads are necessary. The same holds for tape 4 against 0, 1, 3. This uses all six answer partitions, not only the three used to attain the bound.

For the matching honest strategy ask the four-valued chord first. If its answers continue to be consistent with one of the three singleton classes, that class is certified after \(t+1\) repeats. Otherwise, if the first answer is the double class, use the two ternary intervals and the chord in balanced multiplicities to reach distance \(t+1\) in \(h\) total reports, counting that first chord. On a clean path this certifies the true tape. Whenever the designated test has not actually certified a unique candidate within the fault radius, fall back to a full distance-\((2t+1)\) bank. This guarantees correctness, without claiming a sharp worst-case cost for this particular mean-optimal policy.

For a product, the local lower bounds hold regardless of interleaving: freeze all other words and their honest replies, and change only the one site's answers. Summing gives the exact mean under the uniform prior, and taking all true tapes equal to 0 gives the exact honest worst length. Local sequencing attains both. The fixed cost also splits: two product words that differ at just one site require distance \(2t+1\) at that site.

## Adaptive bounds with faulty replies

For the lower bound, run a successful strategy on all-zero tape labels and honest replies. Stop as soon as a unique globally feasible word is known. Immediately before the last read there was a different candidate for that site with exactly \(t\) mismatches, with all other sites unchanged. Otherwise that read could not complete the certificate. Return that rival's answer instead. It now has zero remaining allowance, and the honest word has \(t-1\) remaining. Two live alternatives with allowances \(a,b\) need \(a+b+1\) more reads: each nonconstant reply can be chosen to exhaust at most one allowance, keeping both until all allowances are spent. Hence at least \(t\) further reads.

For the upper bound use the three fixed distance-menu queries cyclically within each site. After \(m\) readings their distance is at least \(\lfloor 2m/3\rfloor\). If \(r\) lies remain when the site begins and this site's actual transcript contains \(e\) lies, it is resolved by \(g(r+e+1)\) reads: any rival is farther than \(r\) from the transcript then. The decoded tape reveals exactly how many lies to subtract from the remaining allowance.

Induct over the sites. The claimed remaining bound with \(n\) sites and \(r\) lies is \((n-1)g(r+1)+3r+2\). After a site with \(e\) lies the sum is at most
\[
g(r+e+1)+(n-2)g(r-e+1)+3(r-e)+2.
\]
The increase in the first term above \(g(r+1)\) is at most \(3e\), while the middle term cannot increase. The one-site start follows by distance \(2r+1\). This proves the bound for all \(N,t\) independently of how the faults are distributed.

The result prices a read channel on the finite register. It is not a claim that the same register has been realized on actual consecutive primes.
