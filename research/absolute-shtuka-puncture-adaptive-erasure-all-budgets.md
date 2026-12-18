# Adaptive all-prime puncture erasures cost E+3, not 2E+2

This settles Shannon's adaptive erasure test at every E on sufficiently long consecutive boards. The [global puncture gcd criterion](https://github.com/eliottcassidy2000/math/commit/dd1dfc965e576c30f0e0a100590d0e68c0c9615b) says that two or more passing omissions certify all the charts exactly when the gcd of their differences is 1. If the gcd is >1, an actual integer counterreport passes all those omissions. A failed observed chart rejects immediately. Thus we need to find a unit-gcd set of surviving omission labels, using yes/no results, with E erasures and no lies.

For E≥2 the exact adaptive worst-case cost is **E+3** on consecutive marks 0,…,n−1 whenever
     
    n ≥ max(2E+2, 1+floor((E+3)^2/4)).

For E=0 the cost is 2, and for E=1 it is 3 on n≥4. In contrast [the fixed-bank cost](https://github.com/eliottcassidy2000/math/commit/f4fe957e9c0ffce98d319afd0a4f00939e682c0b) is 2E+2. The large-board hypothesis is a sufficient bound on board length, not a claim that it is minimal.

## Strategy

Query from the left until there are two surviving labels a and a+d. If d=1, stop. Otherwise the first a labels erased, and the d−1 labels between the two survivors erased, so exactly a+d−1 erasures have already occurred and e=E−a−d+1 remain. Select fresh labels to the right in the class a+1 mod d. Any one of these survives with the first two to give gcd 1. The first e+1 such labels are a+d+1, a+2d+1, …, a+(e+1)d+1. They fit in the board because a+(e+1)d+2 = a+d(E−a−d+2)+2 ≤ 1+floor((E+3)²/4). For the last inequality, (a+d−1) erasures have already occurred, d≥2, and
     
    a + d(E−a−d+2)+2 ≤ d(E+2−d)+2 ≤ floor((E+2)²/4)+2 ≤ 1+floor((E+3)²/4).

At most E erasures plus three successful reads are used. For E=1, read mark 1; if it is erased read 2 and 3, and if it survives try 0 then (if erased) 2.

## Lower bound with an actual integer witness

Answer pass at the first queried label. Before the second pass, erase each queried neighbor of that label; at most two erasures do it. At the next nonneighbor answer pass. Use all remaining erasures on later queries. Through E+2 queries this transcript has at most two passes and, if two, their distance is not 1. If the algorithm stops sooner with only one pass, that pass also fails to certify all charts on a consecutive board with at least four marks. Specifically for two labels at distance d>1, use the integer-valued report F=P_i/p where i is either passing omission and p is a prime divisor of d; F then passes exactly the class i mod p. The good (all integral) report has the same unerased transcript. The adversary therefore forces E+3. For E=1 at least one erasure and two passes can be forced, proving the bound 3.

The minimum feasible n is at least 2E+2 under either strategy: if not, even reading every mark can be reduced by erasing its minority parity to an exact bad majority-class transcript. We leave the exact board-length threshold for E≥3 open. Shannon's E=2 strategy works on six marks: query 2; if erased, run the E=1 method on an ordered four-set whose two tested neighbor pairs are unit differences, e.g. use cyclic order (0,1,3,4,5) by choosing 4 first. If 2 passes query 1 and 3; if both erase choose 4 and 5. With only one remaining erasure after the initial loss, the explicit method on {3,4,5,0,1} reads 4, and if 4 erases the pair 0,1 is safe; otherwise try 3 then 5. This attains the board-length lower bound in that case.

This connects the [fixed/adaptive lie budget](https://github.com/eliottcassidy2000/math/commit/f4fe957e9c0ffce98d319afd0a4f00939e682c0b), [odd-modular Gilbreath plateau](https://github.com/eliottcassidy2000/math/commit/9732d93f6f9a47bddc965b3dec8271676f81d9e7), and [multi-prime CRT chart cover](https://github.com/eliottcassidy2000/math/commit/472f3685797fcdc3a1b04555f75c4ce1150adea8): adaptation is useful here because a successful pair tells you exactly which *one gcd* needs to be broken on that branch. This is a physical test bank for all punctures, not global integrality or absolute-shtuka descent.
