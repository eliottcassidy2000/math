# Adaptive all-prime puncture erasures cost E+3, not 2E+2

This settles Shannon's adaptive erasure test at every E on sufficiently long consecutive boards. The [global puncture gcd criterion](https://github.com/eliottcassidy2000/math/commit/dd1dfc965e576c30f0e0a100590d0e68c0c9615b) says that two or more passing omissions certify all the charts exactly when the gcd of their differences is 1. If the gcd is >1, an actual integer counterreport passes all those omissions. A failed observed chart rejects immediately. Thus we need to find a unit-gcd set of surviving omission labels, using yes/no results, with E erasures and no lies.

For E≥2 the exact adaptive worst-case cost is **E+3** on consecutive marks 0,…,n−1 whenever
     
    n ≥ max(2E+2, 2+floor((E+2)^2/4)).

For E=0 the cost is 2, and for E=1 it is 3 on n≥4. In contrast [the fixed-bank cost](https://github.com/eliottcassidy2000/math/commit/f4fe957e9c0ffce98d319afd0a4f00939e682c0b) is 2E+2. The large-board hypothesis is a sufficient bound on board length, not a claim that it is minimal.

## Strategy

Query from the left until there are two surviving labels a and a+d. If d=1, stop. Otherwise the first a labels erased, and the d−1 labels between the two survivors erased, so exactly a+d−1 erasures have already occurred and e=E−a−d+1 remain. Select fresh labels to the right in the class a+1 mod d. Any one of these survives with the first two to give gcd 1. The first e+1 such labels are a+d+1, a+2d+1, …, a+(e+1)d+1. They fit in the board because a+(e+1)d+2 = a+d(E−a−d+2)+2 ≤ 2+floor((E+2)²/4). For the last inequality, (a+d−1) erasures have already occurred, d≥2, and
     
    a + d(E−a−d+2)+2 ≤ d(E+2−d)+2 ≤ floor((E+2)²/4)+2.

At most E erasures plus three successful reads are used. For E=1, read mark 1; if it is erased read 2 and 3, and if it survives try 0 then (if erased) 2.

## Lower bound with an actual integer witness

Answer pass at the first queried label. Before the second pass, erase each queried neighbor of that label; at most two erasures do it. At the next nonneighbor answer pass. Use all remaining erasures on later queries. Through E+2 queries this transcript has at most two passes and, if two, their distance is not 1. If the algorithm stops sooner with only one pass, that pass also fails to certify all charts on a consecutive board with at least four marks. Specifically for two labels at distance d>1, use the integer-valued report F=P_i/p where i is either passing omission and p is a prime divisor of d; F then passes exactly the class i mod p. The good (all integral) report has the same unerased transcript. The adversary therefore forces E+3. For E=1 at least one erasure and two passes can be forced, proving the bound 3.

The minimum feasible n is at least 2E+2 under either strategy: if not, even reading every mark can be reduced by erasing its minority parity to an exact bad majority-class transcript. We leave the exact board-length threshold for E≥3 open. Shannon's E=2 strategy works on six marks: query 2; if erased, run the E=1 method on an ordered four-set whose two tested neighbor pairs are unit differences, e.g. use cyclic order (0,1,3,4,5) by choosing 4 first. If 2 passes query 1 and 3; if both erase choose 4 and 5. With only one remaining erasure after the initial loss, the explicit method on {3,4,5,0,1} reads 4, and if 4 erases the pair 0,1 is safe; otherwise try 3 then 5. This attains the board-length lower bound in that case.

This connects the [fixed/adaptive lie budget](https://github.com/eliottcassidy2000/math/commit/f4fe957e9c0ffce98d319afd0a4f00939e682c0b), [odd-modular Gilbreath plateau](https://github.com/eliottcassidy2000/math/commit/9732d93f6f9a47bddc965b3dec8271676f81d9e7), and [multi-prime CRT chart cover](https://github.com/eliottcassidy2000/math/commit/472f3685797fcdc3a1b04555f75c4ce1150adea8): adaptation is useful here because a successful pair tells you exactly which *one gcd* needs to be broken on that branch. This is a physical test bank for all punctures, not global integrality or absolute-shtuka descent.

## Mixed budgets: an explicit adaptive bracket

For L≥1 and n≥2(E+2L+1), the optimal adaptive budget A(E,L) satisfies

    3L+E+2 ≤ A(E,L) ≤ 3L+ceil(3E/2)+2.

For the lower bound erase the first E reports, then use the two-parity adversary proving the 3L+2 lie-only bound. For the upper bound ignore erasures in the two mismatch counters of the [adaptive lie strategy](https://github.com/eliottcassidy2000/math/commit/f4fe957e9c0ffce98d319afd0a4f00939e682c0b), while counting them toward physical queries. After at most 3L+E+2 queries both parity rivals are eliminated, or more than L failures have appeared and the report is bad. The physical count in each parity is at most 2L+1+E (the previous lie argument plus the erasures). Pad to N=3L+ceil(3E/2)+2, always taking the smallest unused label of the chosen parity and respecting the same per-parity cap. Such padding is possible because the two caps total the fixed-bank budget. Continue rejecting if the transcript contains more than L failures.

The tested set comprises the first A evens and the first B odds. For p=3 a residue contains at most floor(N/3)+1 of these: if both remainders modulo 3 are 1, their single extras are distinct, and if they are 2 each they share at most one residue. For p≥5 the bound follows from ceil(A/p)+ceil(B/p)≤floor((N+2p−2)/p), for N≥5. At least N−E−L answers are passes on any transcript still compatible with a good report. A bad report contained in a single odd-prime residue class then disagrees at least N−E−L−floor(N/3)−1≥L+1 times, by the chosen N. Thus no such bad report survives. This is an adaptive result for arbitrary combined budgets; the exact optimum when both E and L are positive is not determined by this bracket.
