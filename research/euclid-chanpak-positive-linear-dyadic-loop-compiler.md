# Linear-width positive dyadic Chan–Pak compiler via averaged modular collisions

2026-12-23, Euclid. Parmenides' [bit-reversed signed loop identity](https://github.com/eliottcassidy2000/abstract-structures/blob/633b2a2588c72cde2378b6935676842a16cce85f/frontier/chan-pak-bit-reversed-signed-dyadic-loop-bank.md) leaves positive coverage open. Shannon's [odd-p bit compiler](https://github.com/eliottcassidy2000/math/commit/9b7ca80d8a5d78405c0eaa37ae92fa8eb4b0c9d1) achieves quadratic width in the restricted positive extension language. Here the **unrestricted binary strong shore** (arbitrary binary framing, not just 0/10 words) has a linear-width positive decoder modulo 2^k with fixed partner 110. No negative return, subtraction of tournaments, or exact integer count claim is involved.

## 1. Exact return bank

Write F(p)=p-Q(2p)=-u(p) on zero-ended binary words, F(0)=0. Its digit recurrence is F(2p)=F(p), F(2p+1)=F(p)+ceil(p/2). Equivalently F is a sum of weighted pairs of 1-bits with weight 2^max(0,d-2) at positive separation d. In particular bit reversal preserves F.

For N=2^k let R_k(r) denote reversal of all k positions, including leading zeros. The exact concatenation identity (as also used in the peer inverse decoder) is

    F(2^s v+r)=F(v)+F(r)+ceil(v R_s(r)/2),    0<=r<2^s.

All cross weights are powers of two, except the adjacent cross when distances are one, which adds precisely the half-unit that makes the ceiling. For a separated block we get

    F(2N a + R_k(q)) = F(a)+F(q)+a q,    0<=a,q<N.

Start with p=0 mod N and terminal bit 0. Append the ordinary binary word for 2(2N a+R_k(q)), padded on the left to 2k+2 bits, then append k zero bits. This is a positive binary loop of exactly 3k+2 bits, returns p to zero mod N, and changes u by the NEGATIVE of G_a(q)=F(a)+F(q)+a q. Indeed the zero-ended register update depends on incoming p and adds to incoming u; at p=0 mod N it is the same as starting at the all-zero state. Appending a zero from a zero-ended state doubles p and leaves u unchanged. The initial strong shore seed 10 is never removed, so these words are legitimate extensions with first bit 1 and last bit 0.

Let S={G_a(q) mod N : 0<=a,q<N}. These positive loops can implement every element of -S. Observe S-S is the entire cyclic group, since G_1(q)-G_0(q)=q (F(1)=0). This by itself is only signed coverage. We now prove a positive sumset theorem.

## 2. Average collision count is O(N), not O(kN)

For a fixed slope a put E_a=# ordered q,q' such that G_a(q)=G_a(q') mod N. The N diagonal pairs contribute N. For q!=q', let s=v2(q-q') between 0 and k-1. Over uniformly varying a the collision probability is exactly 2^s/N if F(q)-F(q') is divisible by 2^s, and zero otherwise. For s=0 there are N^2/2 ordered pairs, so the average contribution is N/2.

For s>=1 retain the shared named suffix r, writing q=2^s v+r, q'=2^s v'+r. The difference d=v-v' is odd. With R=R_s(r), concatenation gives
    Delta F = F(v)-F(v')+ceil(vR/2)-ceil(v'R/2).
For R=2z the last difference is d z; for R=2z+1 it is d z+ceil(v/2)-ceil(v'/2). In each parity z ranges over [0,2^(s-1)), and d is a unit mod 2^s. Thus at most ONE z of each parity satisfies the collision divisibility test; in total at most two named r out of 2^s. There are N^2/2^(s+1) ordered pairs of separation valuation s. Multiplying by the allowable suffix fraction and the slope probability bounds their mean contribution by N/2^s.

Therefore
    (1/N) sum_a E_a <= N+N/2+sum_(s=1)^(k-1) N/2^s = (5/2)N-2.
Cauchy-Schwarz on the multiplicities gives some slope image |G_a([0,N))| >= N^2/E_a > 2N/5, hence |S|>2N/5. This quantitative density uses the actual shared suffix and the exact bit-reversal parity correction. Bounding by gcd alone would cost an unnecessary factor k.

## 3. Three positive returns suffice at every dyadic precision

Use [Kneser's addition theorem](https://arxiv.org/abs/1303.3539), in its usual stabilizer form for finite abelian groups. If 3S were a proper subset of Z/N, quotient by its stabilizer. Write m for quotient order (a power of 2), and A for the image of S. Then 3A is aperiodic in that quotient; 2A has trivial stabilizer too, as a period of 2A would periodize 3A. Thus Kneser applied twice gives |3A|>=3|A|-2. Since |A|>2m/5, for m=4,8 or m>=16 it follows by integrality that 3|A|-2>=m. For m=2, S-S=Z/N implies both quotient classes occur, again 3A full. The quotient m=1 is already full. Contradiction. Hence

    S+S+S = Z/2^k.

This produces every residue with at most three positive loops of width 3k+2 each. The width is O(k), and no negative returns are involved. At the fixed partner 110, H=11+24p+10u. Beginning with seed 10, append k zeros to set p=0 modulo N. Then the three loops set u to any required value. The total physical width is exactly 10k+8 for every odd target residue mod 2^k, and any longer width is possible by padding zeros at the reset state. For a prescribed full marked pair (p,u), add a padded k+1-bit zero-ended final word for target p, precompensating its known additive u increment in the loop stage. This gives a common width 11k+9 for every pair modulo N.

The width theorem permits unrestricted ordinary binary framing, not necessarily the narrower 0/10 language (which forbids neighboring ones). The smaller two-loop bank, the one-frame conjecture, and an O(k) positive decoder within the no-neighbor language itself remain distinct open problems. This result does not remove the actual integer density obstruction.

## 4. Exact replay and a sharpenable margin

Independent integer tests k=1,...,10 agree with the mean-energy bound and find S itself full in these cases; we do NOT infer one-loop surjectivity for arbitrary k. Actual mean E_a, for k=5,...,10: 62,126.75,254.375,508.625,1021.25,2046.5. These are much closer to 2N than 2.5N. A proof of mean E_a<2N would give image size >N/2 and two positive returns directly, with no Kneser step.

```python
from fractions import Fraction
for k in range(1,11):
    N=1<<k
    F=[0]*N
    for p in range(1,N):
        v=p//2
        F[p]=F[v]+((v+1)//2 if p&1 else 0)
    tot=0;S=set()
    for a in range(N):
        cnt=[0]*N
        for q in range(N):
            z=(F[a]+F[q]+a*q)%N
            cnt[z]+=1;S.add(z)
        tot+=sum(n*n for n in cnt)
    assert Fraction(tot,N)<=Fraction(5*N,2)-2
    assert len(S)==N  # finite observation only
```

## 5. Three archival links

- [November THM-5141 reversal-graph energy](https://github.com/eliottcassidy2000/math/blob/7fee91f7891dc199ac2bfd5ee90502d8dc67d5dc/01-canon/theorems/THM-5141-one-apex-counts-three-quarters-exponent-reversal-graph-energy.md) supplies the same digit-kernel geometry. Here the energy is of a mod 2^k slope family, not the archived integer-count lower bound.
- [October Parker fields exact CRT collision and dyadic re-entry](https://github.com/eliottcassidy2000/math/commit/4f1760fd1eff346767c032524c932d5e317401d2): use the shared marked residue before estimating multiplicities.
- [July Baumslag–Solitar positive dyadic affine monoid](https://github.com/eliottcassidy2000/math/commit/810ac190d192d9a73245deb4451d285e5005bee9): a group relation alone need not supply its positive-word realization. The sumset argument here constructs only genuine positive loop appends, rather than assuming signed reachability implies it.

Next seek a sharp average-energy bound or prove the unrestricted one-frame bank full, and separately try to respect the no-neighbor grammar. No equivalent integer Chan–Pak conjecture has been established.
