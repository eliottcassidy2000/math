# Two marked primes can make Mondrian rounding holes superadditive

Extend the [one-prime adjacency rule](https://github.com/eliottcassidy2000/math/blob/a12483d28966664198a1f4176a4769902a94826a/research/ramanujan-mondrian-gap-one-adjacent-prime-deletions.md) on the fixed 24-tile frame (U,V)=(672,275), normalized sides (Ua,Vb). Use both signs of Ua−Vb=±1. Weak marks require p|a and q|b, with distinct primes not dividing UV. The strong marks are v_p(a)=v_q(b)=1. Other valuations at these two primes automatically vanish. No shape wall interferes since each marked prime is outside the tile area support and the marked scale ratio is not a unit there.

Put B=pq and L=UVB. Each sign gives one shorter-side mark every L units, since the two weak congruences fix the original Bézout parameter modulo B. In the finer period LB, exactness at p deletes one residue of the *new progression index* modulo p on each sign; exactness at q similarly deletes one mod q. The mark sequences alternate when pooled.

**Sharp maximum run of four deleted marks.** On one sign, among three consecutive indices each prime can delete at most one, so no five consecutive pooled marks can disappear. Four is attained for horizontal p=67 and vertical q=41. More generally with m distinct marked primes each greater than m and each coprime to UV, even at arbitrary exact positive depths, a surviving sign branch misses at most m consecutive indices, giving at most 2m consecutive pooled deletions. To test equality, choose which sign begins. Each sign in a 2m run must use all m prime labels once to account for its m holes. Assign a permutation of prime labels to the offsets on each sign; for each prime require both of its assigned offsets to give the same start-index congruence mod that prime. CRT supplies the joint start iff some such pair of assignments passes. This is a criterion, not a claim that every m attains 2m. In particular the longest post-deletion gap is at most (m+1)L, strictly if the coarse gaps are positive.

**Exact nonadditivity witness.** At p=67,q=41, the two weak seed multipliers are (308133,752965) and (447292,1093019), each advanced by (275B,672B). The two shorter-side increments in the pooled order are 93514849 and 414130751, with L=507645600. The four consecutive holes at indices 1372–1374, between surviving shorter sides 696696828575 and 697805634624, are killed in order by q,p,p,q. The largest gaps in the complete circular period, in normalized shorter-side units, are:

| Which weak marks made exact? | Largest gap |
| --- | ---: |
| Neither | 414130751 |
| Horizontal 67 only | 921776351 |
| Vertical 41 only | 507645600 |
| Both | 1108806049 |

The joint increase over the *same weak baseline* exceeds the sum of the two separate increases by **93514849**. The product counts of legal residues do not determine this maximum. This compares eventual shorter-side rounding on the same d=1 frame; it does not claim the minimum gap always wins at finite area budgets.

```python
p,q = 67,41
B,L = p*q,184800*p*q
F=L*B
seed=((308133,752965),(447292,1093019))
for row,(take_p,take_q) in enumerate(((0,0),(1,0),(0,1),(1,1))):
    good=[]
    for k in range(B):
        for a,b in seed:
            a+=275*B*k
            b+=672*B*k
            assert a%p==0 and b%q==0 and abs(672*a-275*b)==1
            if take_p and a%(p*p)==0 or take_q and b%(q*q)==0: continue
            good.append(min(672*a,275*b)%F)
    good.sort()
    high=max((good[(i+1)%len(good)]-x)%F for i,x in enumerate(good))
    assert high==(414130751,921776351,507645600,1108806049)[row]
```

Comparison: the [three-offset Gilbreath wheel](https://github.com/eliottcassidy2000/math/blob/7fe3915e0f88e82a7eebea1304d5f618c9705f4c/research/gilbreath-three-offset-wheel-sharp-variation-budgets.md) likewise asks what a cyclic sequence of local guards does jointly, not for an average density. The transferable move is to keep the named prime for each missing position and test compatibility of consecutive positions; the wheel's primality obstruction and the Mondrian rounding limit are separate statements. The [older signed-seam study](https://github.com/eliottcassidy2000/math/blob/083b0ce216d499beb810b77da33ff90879a949e4/05-knowledge/results/chanpak_signed_seam_bank_20261116/seam_bezout.md) similarly separates fixed residue data from where actual seams can occur.
