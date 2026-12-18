# Noisy all-prime puncture tests: sharp six fixed versus five adaptive

[Erdős's common one-deletion gcd bank](https://github.com/eliottcassidy2000/math/blob/dd1dfc965e576c30f0e0a100590d0e68c0c9615b/research/absolute-shtuka-puncture-gcd-global-chart-bank-set-cover.md) is a noiseless test of whether *all* punctured charts are integral. Now read just a yes/no integrality report for each chosen chart, with up to E erased reports and L altered bits. This is a test of all punctures, not recovery of their values or a test that the full board itself is integral.

Assume consecutive integer addresses 0,…,n−1. Each chart omits one address; distinct physical reads are required. For E+2L≥1 the exact fixed-bank size, provided feasible, is **2(E+2L+1)**. There is no such bank if n is smaller. With one wrong bit and no erasures, the sharp adaptive size is **five**, versus **six** fixed, for every n≥6. Both claims hold even when the underlying raw reports are known integers.

## Which binary traces are actually possible?

Call the report good if every puncture is integral. Its honest binary trace is all pass. For a bad report with at least two passing omissions, the gcd of differences among its passing labels must exceed one, by the noiseless criterion. Thus all its passing omissions lie in one residue class at some prime. A trace with zero or one passing omission is contained in such a class as well. Conversely any residue class with at least two members can be the *exact* passing set: pick a label i in the class and take the rational interpolant F=P_i/p, P_i the monic root product omitting i. All raw values are integers: only the value at i can be nonzero, and the numerator contains a factor divisible by p from another member of the class. Puncture j is integral iff p divides a_i−a_j, since P_i−P_j=(a_i−a_j) times a monic polynomial up to sign. This makes the parity classes actual adversarial reports, not just a combinatorial model.

## Fixed bank

The minimum distance to a bad trace must exceed E+2L. This is the usual binary separation: if the distance is smaller, erase up to E differing positions and split the remaining differences between two error balls of radius L; if larger, these balls are disjoint. A fixed bank must contain at least E+2L+1 omissions of each parity, by the two actual parity traces. Conversely in any 2(E+2L+1) consecutive omissions, no residue class at any prime contains more than E+2L+1 of them. The bad trace is therefore far enough away. When n is too small and E+2L≥1, a larger parity class has at least two members unless n≤2; hence the same impossibility follows from that actual trace (for n=2 all integer reports already pass each singleton, a degenerate exception). For a nondegenerate integer board n≥3 both parity traces are available when n≥4; at n=3 the majority class alone rules out the claimed noisy budgets E+2L≥1.

## Five adaptive reads, exactly

With one possible lie, first read labels 0,1,2,3. If all four pass, accept: any bad report honestly passes at most two. If two or more fail, reject. With one reported failure at f, a bad report would have to pass two of the three reported passes honestly and fail at f honestly. Only differences 2 or 3 among those labels are nonunits. The bad report's residue class is therefore in the following list:

    f=0: odd                  → read 4
    f=1: even or 0 mod 3      → read 5
    f=2: odd or 0 mod 3       → read 4
    f=3: even                 → read 5

The chosen fifth label misses every remaining class. Any bad report already needed its lie among the first four; the good report likewise has spent its lie. The fifth honest answer distinguishes them.

Four adaptive reads cannot suffice, even if given arbitrary labels to query. Answer pass at the first two queries. If both labels have the same parity, the actual bad trace of that parity matches both; the last two queries can be answered to split discrepancies between its one-lie hypothesis and the good hypothesis. If their parities differ, each bad parity trace has spent one lie. Answer pass at the third query, then keep the bad trace of that third label's parity. It has still spent only one lie. Answer the fourth query according to that bad trace, spending at most one lie on the good hypothesis. In all cases there is an indistinguishable transcript. For n=4 or 5 even all distinct omissions cannot tolerate one lie, because the full honest trace of the majority parity is at distance at most two. The n=3 case has distance one.

The [CRT hypergraph bank](https://github.com/eliottcassidy2000/math/commit/472f3685797fcdc3a1b04555f75c4ce1150adea8) treats chart erasure by intact cover multiplicity, the [Gilbreath plateau](https://github.com/eliottcassidy2000/math/commit/9732d93f6f9a47bddc965b3dec8271676f81d9e7) uses a bad read to exclude a whole phase, and the [three-chart Tor seam](https://github.com/eliottcassidy2000/math/commit/e8dc4fd741509320e249d67e58797360830954e2) distinguishes passing local comparisons from possessing one global lift. Here the adversarial phase is a prime residue class and the saving comes from choosing a label outside the remaining classes.
