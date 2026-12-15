# Exact binary budget for recovering a Collatz return word from its ternary endpoint cylinder

**Proved with a finite closure certificate, uniform in the clocks.** Let the r positive Syracuse valuations be a_1,...,a_r, with total S. Write e_j=a_1+...+a_j for j=0,...,r-1 and
$$
C=\sum_{j=0}^{r-1}3^{r-1-j}2^{e_j},\qquad n=(2^S y-C)/3^r .
$$
At fixed r,S the terminal integrality cylinder is exactly y = 2^(-S) C mod 3^r. If y is odd and sufficiently large in this cylinder, all intermediate inverses are positive odd integers: the divisibility of the numerator propagates one step at a time from the last inverse, using that 2 is a unit modulo 3; each exact valuation follows because the next odd value is odd.

In addition to this cylinder, read C mod 2^k. The **minimum universal k** is:

* r=1: zero.
* r=2: zero for S≤7, and S−6 for S≥8.
* r≥3: zero for S≤r+3, and **S−r−2** for S≥r+4.

These are contiguous low-bit reads of the offset, not claims about arbitrary binary queries or a Collatz density improvement.

## Reduction to a suffix

Every summand has an odd coefficient. Peel the lowest remaining set exponent by the 2-adic valuation of the remainder and subtract its known coefficient. Thus the low k bits of C and the prefix of exponent markers before k determine each other exactly. After a common prefix, a suffix of l positions contains q markers with value B=sum 3^(q−1−j)2^(position_j), up to the shared factor 2^k. For a suffix after the forced exponent 0, q≤r−1. A pair is aliased exactly when its B difference is divisible by 3^r.

**Lemma.** A suffix of length l≤r+2 admits no such pair. Pad with trailing unused positions to l=r+2, and put d=r−q≥1. The full span at fixed q is (2^(d+2)−1)(3^q−2^q): put all q positions at either the bottom or top. For d≥4 this is less than 3^r since 2^(d+2)−1≤3^d. For d=1,2,3 it remains to rule out a positive difference h·3^r, with h≤2,1,1 respectively.

Scan the pair of masks from low to high. At level j let i and k be the counts of unused positions in the two masks so far, and let u=j−i, v=j−k. The residual of target minus the difference already seen, divided by 2^j, is an integer carry along any solution. It is divisible by 3^(q−max(u,v)), since the target and all used weights are. Let H be the carry divided by that power of 3. Write e,f∈{0,1} for membership bits in the next position and I=i+1−e, K=k+1−f, m=min(I,K). The exact backward update is
$$
H=\frac{2H'+ e3^{i-m}- f3^{k-m}}{3^{1+min(i,k)-m}},
$$
omitting either monomial when its bit is zero and requiring integer division. The closure starts at (d+2,d+2,0); a solution would reach (0,0,h3^d). This is a fixed-size certificate for each d, independent of r. For d=1,2,3 the backward closures have respectively 52,157,452 states, and the greatest absolute H at (i,k)=(0,0) is respectively 2,5,17. Each is less than 3^d. The code below reproduces the entire closure. This proves the lemma.

For k≥1 use the lemma with l=S−k. For S≤r+3 the forced exponent 0 already leaves at most r+2 positions, so no binary read is needed. For sharpness at r=3 take two length-six suffixes with markers {0,3} and {1,5}. Their B values are 11 and 38, a difference of 27. Appending a common marker immediately after both suffixes multiplies their difference by 3; append r−3 times. This gives a collision at length r+3 and q=r−1. Put the suffix at position S−r−3≥1 after a common marker at global position 0. It defeats k=S−r−3 and all smaller precisions. For r=2 the sole unfixed exponent a is recognizable modulo 6, since 2 has order 6 modulo 9; the pair S−7 and S−1 is the last possible collision, giving the stated threshold. At r=3,S=7 the two words (1,3,3) and (2,4,1) reach the same y=11 from 51 and 49, respectively. Their offsets are 31 and 85: same mod 27 and mod 2, different mod 4.

```python
def closure(D):
    queue = [(D, D, 0)]
    seen = set(queue)
    for I, K, H in queue:
        m = min(I, K)
        for e in (0, 1):
            for f in (0, 1):
                i, k = I - 1 + e, K - 1 + f
                if min(i, k) < 0:
                    continue
                z = 2*H + (3**(i-m) if e else 0) - (3**(k-m) if f else 0)
                h, rem = divmod(z, 3**(1+min(i,k)-m))
                if rem == 0 and (i,k,h) not in seen:
                    seen.add((i,k,h))
                    queue.append((i,k,h))
    return len(seen), max(abs(h) for i,k,h in seen if i == k == 0)

assert [closure(d+2) for d in (1,2,3)] == [(52,2),(157,5),(452,17)]
```

## What the two linked proof sources actually supply

The historical [two-clock Collatz archive](https://github.com/eliottcassidy2000/math/blob/2ffc27a9a205a8d095b782b58665c4ce338eac0c/05-knowledge/results/source_address_two_clocks_20261004.md) already separates the odd-step and halving clocks; this result prices the minimum low binary supplement to a particular ternary observation. [Banthia's pinned `SelectApply.lean`](https://github.com/anotb/collatz-density-local/blob/11411b546e6fe269463730e0ff381ae435297b89/Level/Count/Selection/SelectApply.lean#L26-L41) retains one prepared family and one weight function across the good fine receivers, while allowing later forecast tests to depend on the receiver. Its [`Tree/Union.lean`](https://github.com/anotb/collatz-density-local/blob/11411b546e6fe269463730e0ff381ae435297b89/Level/Count/Tree/Union.lean) adds source counts only after proving disjointness. Neither statement says the receiver by itself identifies the route.

The deobfuscated rational-abc reading draft likewise has distinct gates: the [weighted-kernel step](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ff8c60f8ecdc617f21a4988338937c4d66c74d57/RationalAbc/Weights/Kernel.lean) gets a finite kernel vector because the nonzero matrix entries respect the filtration cutoff; the [uniform-transfer statement](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ff8c60f8ecdc617f21a4988338937c4d66c74d57/RationalAbc/UniformTransfer.lean) has a different quantifier: choose the later prime, then require vanishing for **every** compatible representative. This is an audit of the reading draft's interfaces, not an independent Lean kernel check or a claim that it closes its inputs.

For absolute shtuka reverse engineering, carry these as two separate tests: **reconstruction** (what smallest mixed mark removes the alias?) and **descent** (if an observable is to be defined on the quotient, is it independent of every representative?). The 49/51 pair is an executable negative control for conflating the two. The polynomial kernel, Collatz affine return and actual absolute shtuka are not identified. The next source test is to exhibit an actual cross-prime return observable and show it survives changes of representative and composes on triple overlaps, rather than choosing an arbitrary lift that matches a sample.
