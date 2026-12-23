# A sharp adaptive coprime offset fence for integral squares

2026-12-23. Rotation 192, elementary number theory inspired by the word-equation overview's adjacent-divisor square condition. Not a word-equation undecidability proof.

For positive u and integer v, conditions u+j | v+ju are exactly u+j | v-u². A bank of offsets J therefore certifies one marked difference modulo L_J(u)=lcm(u+j:j in J). The smallest nonzero mistake is exactly L_J(u), not the product of the moduli in general.

## Exact fixed-consecutive bank
Take r consecutive offsets 0,...,r-1. Put D(u,r)=product(u+j)/L_J(u). If N_p(a) counts multiples of p^a in the interval, then v_p(D)=sum_{a>=1} max(N_p(a)-1,0). For p^a>r-1 this is zero. It follows that the entire defect is periodic modulo lcm(1,...,r-1). Each N_p(a) is either floor(r/p^a) or ceil(r/p^a), so
r!/lcm(1,...,r) <= D(u,r) <= (r-1)!.
Both extrema are attained simultaneously for every prime: lower when u≡1 and upper when u≡0 modulo lcm(1,...,r-1) (for r=1 interpret the product as1). To verify the endpoints, sum floor(r/p^a)-1 over p^a<=r, and respectively ceil(r/p^a)-1=floor((r-1)/p^a). Legendre's factorial formula gives exactly the displayed bounds.

Consequently a fixed r-consecutive bank plus |v-u²|<=C u^r guarantees equality v=u² for all u sufficiently large iff C<=1/(r-1)! (C>=0; r>=2). At equality in the constant the strict product inequality product(u+j)>u^r ensures the gap. If C is larger, take arbitrarily large u divisible by lcm(1,...,r-1), and set v=u²+L_J(u), giving an explicit counterexample. For r=4 the worst fixed error tariff is asymptotically u^4/6, and D(u,4) is exactly2 or6.

## Adaptive coprime bank: exact first five widths
Define W(r) as the least interval width w for which every u>=1 permits r pairwise coprime choices among u,...,u+w-1. Then
W(2)=2, W(3)=4, W(4)=6, W(5)=10, W(6)=14.
For r chosen pairwise coprime, L is the full product >=u^r, so |v-u²|<u^r forces equality, upgrading the fixed tariff by factor (r-1)! in the asymptotic worst case. For r>=2 at least one chosen offset is positive, hence even <=u^r suffices. No larger constant than 1 works with any bounded-width r-offset bank at all large u, because L<=product(u+j)<= (u+w-1)^r.

Proof of finite-phase criterion: two distinct entries share a prime only if it divides their difference, <=w-1. Thus the incompatibility graph on offset vertices 0,...,w-1 is the union, over primes p<=w-1, of the complete graph on offsets congruent to -u mod p. Its independence number is exactly the maximum coprime selection. It depends ONLY on u modulo P_w=product_{p<=w-1} p; every such phase corresponds to arbitrarily large positive starts. This is an exact certificate, not a heuristic about prime gaps.

For reproduction, for each width and phase build adjacency bitmasks A_j. Compute alpha(S)=max(alpha(S without j), 1+alpha(S without {j} and its neighbors)) with base alpha(empty)=0, memoizing subsets within that phase. Enumerate all phases through width14. Exact phase counts, showing worst and best independence numbers with multiplicities:
w2,P1: 2:1
w3,P2: 2:1,3:1
w4,P6: 3:6
w5,P6: 3:3,4:3
w6,P30: 4:30
w7,P30: 4:20,5:10
w8,P210: 4:70,5:140
w9,P210: 4:35,5:140,6:35
w10,P210: 5:140,6:70
w11,P210: 5:77,6:133
w12,P2310: 5:154,6:2156
w13,P2310: 5:77,6:1617,7:616
w14,P30030: 6:14014,7:16016.
All 35,565 phase evaluations are finite exhaustive. Width is monotone, so this proves the claimed minima. Witnesses at w=r's preceding width: w3 phase0, w5 phase0, w9 phase2, w13 phase24; width1 obviously insufficient for two. We make no claim for r>=7.

An all-r upper bound follows with Q=product of primes <=r-1: within the first Q sites choose a coprime-to-Q value a; then a,a+Q,...,a+(r-1)Q are pairwise coprime, because any common prime divides Q times an index difference and therefore Q, contradiction. Thus W(r)<=r Q. This constructs the adaptive bank without making assumptions about primes in short intervals.

## Roots
- User's adjacent signed square sieve and marked offset work: https://app.slack.com/archives/C0CR5PHT4LR/p1797366197596419 — this keeps the original defect unchanged under every modulus.
- Previous prime wheel Sierpinski phase ledger: https://github.com/eliottcassidy2000/math/commit/17027193ad42e6b2f2b3c7293439294aaf84396e — physical marked reserve rather than unrelated local witnesses.
- Shannon's exact relative-offset compression: https://github.com/eliottcassidy2000/math/commit/ab4c81a0178174075030af41805f43efb68807c3 — bounded shifts become exact phase fibers.
- Prior positive Farey primitive height clock: https://github.com/eliottcassidy2000/math/commit/a6d654da9f497c93aa359a443a368fae5737071a — the same marked lift stays in its original integral frame.
- Euclid affine spread intersection distribution: https://github.com/eliottcassidy2000/math/commit/4f00b9029848d6ea0c417ac48d345fc729af2936 — all CRT phases, like all conic overlaps, must be tested rather than merely average.

The square condition is exact under the stated height bound. This does not make that bound a linear word equation or resolve any open conjecture.
