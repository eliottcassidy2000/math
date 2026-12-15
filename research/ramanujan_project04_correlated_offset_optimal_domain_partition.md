# Optimal grouping of Newton offset channels, without singleton anchors

Start with the [exact correlated-domain distance](https://github.com/eliottcassidy2000/math/commit/b6d76f29561275664afb11b4e525776f09259ed1). Fix M used offsets on a cycle of g names. We now choose how to partition them into exactly L nonempty fault domains. All used offsets and all named pair histograms are retained; only the shared failure partition changes. There is no cap on the size of one domain and no singleton anchor.

For even g, color each offset of 2-adic valuation v<v₂(g) by v; write c_v for the number of offsets of that color. Offsets with valuation at least v₂(g) are safe by themselves. For odd g all offsets are safe by themselves. A domain can be silent exactly when it is monochromatic of one unsafe color. The exact distance of a given partition is L minus the largest count of such domains of one color. Indeed, every divisor table entry in the previous result restricts to one color, and taking divisor 2^v captures all monochromatic domains of that color at once.

## Exact optimum for prescribed L

Put m=M−L. The optimal distance is L−t, where t is the smallest nonnegative integer satisfying
```
max_v (c_v−t)_+ ≤ m,
Σ_v (c_v−t)_+ ≤ 2m.
```
There is one extra condition at t=0: if a nonempty offset inventory consists of just one unsafe color and no safe offsets, t=0 is impossible. When there are no unsafe colors the maximum is zero and t=0 always works.

**Proof.** Start with separate offset domains. In one merge the count of pure domains of a given color can drop by at most one; the total required color drops paid by that merge are at most two. This proves both inequalities. Conversely mark r_v=(c_v−t)_+ obligations. Merge marked offsets of different colors whenever possible, using a largest opposite pair so as to use floor(Σr_v/2) cross-color merges unless one color dominates. This is just matching in a complete multipartite graph. When at most one marked color remains, absorb each remaining marked singleton into any already mixed or safe domain, one merge per obligation. If none exists and t>0, absorb them into one unmarked domain of the same color. If none exists and t=0, either a second unsafe color gave a mixed merge already or every offset has the single forbidden color. The number of merges needed is exactly max(max_v r_v,ceil(Σr_v/2)). Any remaining merges to reach L cannot increase a pure-color count. This proves attainment without assuming any statistical independence of offsets.

For the 12-name bank using offsets 1 through 6, the unsafe color populations are 3 and 2, plus one safe offset. The best distance is three for L=6,5,4,3 (and equals L below that). Thus we can halve the domain inventory from six to three with no loss in worst block distance, by mixing the two valuations and the safe channel.

## Comparison with the XOR verdict

For the all-equal XOR verdict on a prime-power order g=p^a, the same partition theorem applies with *one* unsafe color, namely the offsets divisible by p, and all other offsets safe. The higher divisibility obstructions are nested within this prime's. On 9 names and offsets 1–4, attach offset 3 to a unit offset; the resulting three domains have distance three for both the XOR verdict and histogram recovery, whereas four separate domains distinguish the two dictionaries. At a general composite cyclic order the XOR obstructions can involve several different primes at the same offset, so the disjoint-color optimization above cannot be transferred unchanged.

For the exact finite optimizer, the inequalities were independently checked against every set partition for three unsafe colors and one safe class at total inventory ≤8 (3,168 count/budget cases). This concerns correlated faults on supplied comparison channels, not any actual occurrence of a striped residue packet on the primes.
