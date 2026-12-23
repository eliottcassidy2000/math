# A bounded marked odd-table bank cannot distinguish a primitive long rational Collatz cycle

2026-12-23. **Proved:** a constructive indistinguishability theorem, including adaptively placed intermediate marks and exact repair for a single reversed run. It extends the [Zero-Regiment coalescence/height repair](https://github.com/eliottcassidy2000/math/commit/e52a39e22fc0cb899b170f3d4adee526dc9f9e33) and the earlier [local Smith and height comparison](https://github.com/eliottcassidy2000/math/commit/48413df9c9d466459ebcb275010632c450659521). This concerns finite local observers, not a positive integer Collatz counterexample.

Use shortcut O(x)=(3x+1)/2 and E(x)=x/2, also defined on rational 2-adic integers with odd denominator according to their parity. Let M be any fixed odd modulus (the lcm of all named odd-table moduli), M=3^e U, gcd(U,3)=1. Let L=ord_U(4/3), or L=1 if U=1. Put N=4^k-3^k and choose arbitrarily large k≡1 mod L. The word W=(OE)^k has fixed point 1. Replace L consecutive pairs at positions i,...,i+L−1 by EO to produce W'. Both words have slope 3^k/4^k, and their affine numerators differ by exactly
 Delta=4^i 3^(k-i-L)(4^L-3^L).
If i>=ceil(h/2) and k-i-L>=e then 2^h M divides Delta. Since gcd(k,L)=1 the elementary strong divisibility identity for 4^t−3^t gives gcd(N,4^L−3^L)=1; gcd(N,6)=1. Consequently gcd(N,Delta)=gcd(N,M)=1 (every odd prime of U divides 4^L−3^L), and W' has positive fixed point 1+Delta/N with **full reduced denominator N**. If choose i<k/2 and k sufficiently large, Delta/N tends to zero. The fixed points agree modulo each named odd table and modulo 2^h.

Every finite parity word has a unique compatible start residue modulo 2^(2k). The rational solution of its affine fixed-point equation has that residue (since the coefficient of x after subtracting its return is odd); thus the rational point really follows W', with no invented branch symbols. The word is primitive: it has a nonalternating edge at a seam of the reversed bank, but has an alternating suffix longer than k, so a proper cyclic period (dividing 2k and at most k) would propagate alternation everywhere. This yields a positive rational cycle of minimal length 2k, not just a multiple traversal.

## Intermediate and adaptive marks

A chart can expose the state modulo M or the following h parity bits at a marked step, and can expose the composed affine map modulo M on intervals between marked endpoints. On the integer cycle transcript, consider any deterministic rule that selects o(k) such probes, possibly adaptively. Choose k large in the progression above; there is an unmarked interval of length at least 2L+2h+4 among the first k shortcut positions (after the fixed initial prefix). Place the reversed bank on complete pair boundaries inside this gap, at distance at least h from its endpoints. Every probe on the original transcript is then separated from the edit bank.

Before the bank, the parity word is unchanged and the state difference Delta/N is zero modulo M; each common affine branch keeps it zero. The complete bank's two affine maps agree modulo M because the bank's carry difference 4^L−3^L is divisible by U, and is subsequently multiplied by 3 per pair. For the complete **bank alone** this is enough for U, but not necessarily 3^e: to restore the full M before any later observation, reserve e ordinary OE pairs immediately after the bank. Their composition multiplies the carry difference by 3^e/4^e, hence kills the missing 3-power. Enlarge the unmarked interval to 2L+2e+2h+4 accordingly. All later states and all intervals between marked endpoints agree modulo M. At every marked position the next h parity bits coincide, so the two rational states lie in the same modulo-2^h cylinder as well. Induction on the tester's transcript ensures it asks exactly the same queries on W'.

The full composed affine packets also agree modulo M; in every homogeneous degree their pullbacks are conjugate by translation of the fixed point by Delta/N, integral at every named prime. In degree one use the cleared fixed-point comparison matrix 4^k I − [[3^k,C],[0,4^k]], namely [[N,−C],[0,0]]. Its only nonzero Smith invariant is gcd(N,C), equal to N for C=N and 1 for C=N+Delta. Thus the Smith discrepancy lives exactly at primes dividing N (the fixed-point denominator is the decisive global mark). Thus sparse intermediate marking is not a substitute for a global denominator or height budget. This statement excludes neither adapters that read the entire parity word nor tests choosing arbitrary new primes, nor tests inspecting the reduced rational denominator itself.

### Exact repair / information cost

For the single reversed-run family, an observer allowed to read a named pair orientation can locate a reversal by hitting the length-L interval of modified pairs. If the possible starts form a consecutive interval [a,b], the smallest fixed hitting bank has exactly ceil((b-a+1)/L) reads: greedily pick a+L−1, a+2L−1,...; disjoint admissible intervals give the matching lower bound. Feedback along the all-original transcript cannot improve this worst-case count. This gives a constructive linear-in-length repair, rather than declaring the charts useless. Larger flexible query classes need their own budget theorem.

## Explicit compact replay, not a new integer cycle

The following shorter (nonconsecutive) reversal instance survives the same fixed end-of-word moduli and prefix. Take k=101, S={6,7,12,14,15,16,17,18,19,23,25,27,28,30}, M=27*23*47*89*257=667594251; use Delta=sum_{i in S}4^i 3^(k-1-i). Exact replay:
```python
from math import gcd
k=101; S={6,7,12,14,15,16,17,18,19,23,25,27,28,30}
M=667594251
N=4**k-3**k
Delta=sum(4**i*3**(k-1-i) for i in S)
assert Delta%(2**12*M)==0 and gcd(N,Delta)==gcd(N,M)==1
x0=x=N+Delta; seen=set()
for i in range(k):
    for b in ([0,1] if i in S else [1,0]):
        assert x%2==b and x>0
        seen.add(x); x=(3*x+N)//2 if b else x//2
assert x==x0 and len(seen)==202
```
The denominator is 6427752177034414969605652335371541026699515111313065018639501 and Delta/N ≈1.12336e-9. The two endpoint affine packets agree on every fixed table of this bank; none of these 202 positive rational states is an asserted new integer trajectory.

## Archive connections

- [Degree-two odd-table reconstruction](https://github.com/eliottcassidy2000/math/commit/29096781b4071792776ba7c0c85d9c15cced0657): exact local structure can be preserved without global integrality.
- [Nilpotent Syracuse finite sections](https://github.com/eliottcassidy2000/math/commit/cac59265c57e388aaf6fc103eda0b63944af369a): loss of fixed residue precision is not loss of named arithmetic trajectories.
- [Odd-table prime-depth migration](https://github.com/eliottcassidy2000/math/commit/b5d5f65d564df51f95324674ae261d5570e7cf79): the moving prime divisor of 4^k−3^k is an actual missing piece, not arbitrary fixed noise.

This provides a lower bound on an explicit observer class and a matching marked-word repair. It complements the ZRC repair: a locally synchronized chart is useful, but a proof about natural numbers needs a genuine endpoint denominator/height certificate.
