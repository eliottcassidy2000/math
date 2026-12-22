# Two-pulse OR feasibility: all-degree enumeration and the odd-pair minimum-flat exclusion

22 December 2026. Independently derive and count the full two-pulse pin menu (Hardy independently reports the same feasibility rules; Hadamard closed s=2). New all-degree pointwise exclusion: **no feasible pair of distinct odd pulses can attain the minimum-flat weight 2^(s+1)-2**, at any k, s>=2. This supplies one recursive part of [Euclid's second-weight classification](https://github.com/eliottcassidy2000/math/blob/64b339f062c538cfd6f33120165006c64f5b542b/research/euclid-gilbreath-or-two-pulse-second-weight-obstruction.md), and is complementary to [Erdős's single-pulse law](https://github.com/eliottcassidy2000/math/blob/e8aea579c86427df09a7e6ef4667887def667dd1/research/erdos-gilbreath-prime-switch-or-single-pulse-all-moment-degrees.md).

Model: f is binary on N=2^k, h=Zf (subset-zeta transform). Moment degree <=s fixes h at i with at most s missing binary digits. The mod-3 necessary prime switch model is no isolated interior 1 in h. For p=delta_a+delta_b, a<b, all unpinned h sites can initially be filled with 1 and then isolated unpinned ones erased, so feasibility is exactly absence of a forced pinned 010 triple. All counts here are for this necessary residue model, not actual consecutive-prime realization.

## 1. Complete all-degree feasibility

Number bits 0 through k-1. For both even pulses, Zp occurs in adjacent equal pairs, hence valid. For both odd pulses every even site is zero; a pinned interior odd site i is dangerous precisely when its nonempty missing-bit set T has |T|<=s-1 and |T|+min T<=s+1 (these bounds express pinning both neighbors). Its h value is 1 iff exactly one pulse avoids T. Taking T singleton forces agreement in bits 1 through s. For s=2 these are the only possible T. For s>=3, if pulses differ in any higher bit u and share a missing bit t<s, take T={t,u}; this forces 010. Conversely if they share the first s+1 bits and their first s bits are all ones, then every T with minimum <=s-1 intersects both pulse supports, and T with minimum s must be a singleton; neither can distinguish the pulses. Thus odd pairs are feasible iff they agree mod8 at s=2, or at s>=3 agree mod 2^(s+1) and share s trailing ones.

Mixed pair, A even, B odd. A forced even isolated center exists iff bit1 of A and B agree: if they do, i=N-2 is a forced 010 (all 3 pins for s>=2). If they differ, any even i with both h_i=1 and h_(i+1)=0 must contain both pulses after adding bit0. Since one pulse has bit1=1, i contains bit1 and i-1 removes bit1 and sets bit0; exactly one pulse survives there, ruling out that isolation.

For an odd center i, let T be its missing bits and t=min T. To have isolated 1 it is necessary and sufficient that B avoid T, A intersect T, and A intersect (T without t) union {0,...,t-1}; the latter is the missing-bit set of i+1. As A is even and the pins require |T|<=s-1 and |T|+t<=s+1 (i+1 has |T|+t-1 missing bits). Combining i-1's |T|+1<=s gives the two sharp cases:
* singleton T={t}: t<=s, bit t in A but not B, and a smaller positive bit in A;
* pair T={t,u}, t<u: s>=3 and t<=s-1, both absent in B, u in A.
Every bad T reduces to one of these smaller witnesses: if the intersection with A is only t, use singleton; otherwise use t with one larger A-bit. Conversely both witnesses force the triple. This gives a bit-local O(k) test (suffix-OR for the higher bit search) rather than an address-by-address 010 scan.


## 2. Exact cardinality formulas (new closed all-degree count)

Write C(v,2)=v(v-1)/2, 2<=s<k. The feasible two-pulse count is

    F(k,2) = C(2^(k-1),2) + 4 C(2^(k-3),2) + 7*4^(k-3)
           = 17*4^(k-3) - 4*2^(k-3).

The impossible count is therefore 15*4^(k-3).

For s>=3 define
    M(k,s)= (5*3^(k-2) - (2^(s-1)+1)*3^(k-s))/2
              + (3*2^(s-2)+1)*4^(k-s-1).
Then

    F(k,s)=C(2^(k-1),2) + 2 C(2^(k-s-1),2) + M(k,s).

(The first summand is even/even; second is odd/odd; third is mixed.)

Derivation for mixed s>=3: if B has bit1=0 and A has bit1=1, the pair obstruction forces A's higher set to be contained in B's. This gives 3^(k-2) choices. Otherwise B bit1=1,A bit1=0. Let t be B's first missing bit after bit1. For t=2,...,s-1, the lower bits of A are free unless A has t, in which case all lower bits must be zero. The higher A-set must be contained in B. Thus (2^(t-2)+1)3^(k-t-1) choices. For t=s this count has 4^(k-s-1) instead of the 3-power, since the pair witness is no longer pinned. If no B-bit through s is missing, all lower A-bits and both higher sets are free: 2^(s-1)4^(k-s-1). Summing yields M. At s=2, the mixed low-3-bit choices are precisely seven patterns, with higher bits unconstrained, giving 7*4^(k-3).

The number of literally valid weight-two pulses (before repair) is for all k>=2

    W2(k)=C(2^(k-1),2)+(5*3^(k-2)-1)/2.

For odd/odd the transform is nonzero only at odd sites, and vanishes at the final site (even pair parity); hence never valid. Mixed validity uses the same missing-set witness test without a cap s: the A1=1 case gives 3^(k-2), B1=1 case sums (2^(t-2)+1)3^(k-t-1) for t=2..k-1 and adds 2^(k-2) when B has all higher bits set. The sum simplifies to the displayed mixed term. The full-degree s=k-1 pin count equals W2 (h_0 unpinned does not add a feasible pair).

All-degree feasibility formula replayed for 246,300 pair/degree/size cases through k=8 (directly tested every pinned triple); counts also matched the affine-flat replay through k=7.

## 3. Why every feasible odd pair misses the B-2 minimum-flat rung

This is independent of the feasibility count. Put B0=2^(s+1). A nonzero correction in the degree-s moment kernel RM(k-s-1,k) has weight at least B0, and every minimum word is the indicator of an affine (s+1)-flat F (the classical classification, see Euclid's proof source). For p=delta_a+delta_b with both a,b distinct odd, a repair of weight B0-2 requires F containing both.

Let t be the lowest differing bit of a,b (t>=1), and i=N-1-2^t. Then the three original transform bits h_p at i-1,i,i+1 are 010: the coatom i contains exactly one pulse, and its neighbors are even. At i, the affine flat F intersected with the coordinate subspace supported on i has either zero or at least 2^s points (one imposed linear equation). At i-1 one additional bit is forced zero; its intersection has size zero or >=2^(s-1), still even since s>=2. At i+1, all bits t and above are ones and all lower bits zero. The nonzero direction v=a XOR b belongs to the direction space of F and is supported on i+1 (its lowest nonzero bit is t). Therefore translating by v pairs the intersection, making its size even. Thus the entire triple Z1_F at these locations is 000. It cannot repair the isolated 1. Contradiction.

Consequences:
* every feasible odd pair has minimum weight >=B0 (or >=3B0/2-2 if no minimum flat containing exactly one pulse succeeds; the latter uses the known second-weight gap).
* At s=2 at least 4 C(2^(k-3),2) pairs are excluded from the 6-pulse rung; at s>=3 at least 2 C(2^(k-s-1),2) are excluded from the B0-2 rung. These grow across all dyadic scales, not only a finite search.
* More generally for any repairing affine (s+1)-flat F and an odd pair a,b, at EVERY differing bit j the coatom and its predecessor get even contributions; hence its successor must get odd contribution, exactly a singleton intersection. Let t,T be the smallest and largest differing bits. Necessarily the projection of the direction space to the first t low bits is injective, and F has exactly one point whose first t bits are zero; that point's first T bits must all be zero. The latter condition is a named carry-seam mark. This also excludes minimum flats containing neither or one pulse if their projection fails the mark. It does not assert that this necessary condition suffices for all other interior triples.
* Same local test for arbitrary even-size sets of odd pulses: if an odd number of pulses avoid bit j, then an affine flat correction must have singleton intersection with the subspace of addresses supported on i+1. A nonzero direction supported there prevents repair. This lets one exclude a whole family of flats by a linear projection test rather than evaluating every h address.

The exact flat replay through k=7 agrees: in the quadratic case every feasible odd pair is excluded from B0-2, with no exceptions. This leaves mixed pairs and the distinction B0 vs second weight for further construction.

## 4. Recursive transport

Split high bit with f=(u,v); define w=u+v. Its transform is h=(Zu,Zw). Degree-s moment constraints on w are sums of those on the full source; degree-(s-1) moments on v are the high-bit moments, hence also determine those on u. Weight identity is
    wt(f)=wt(w)+2 wt(u outside supp(w)).
Thus the exact next recursion minimizes the extra cost over u in a lower-degree fiber while maintaining the two named seam bits at the end of Zu and beginning of Zw. Each half maintains internal no-010; the only new conditions concern its two boundary positions. This retains the necessary coatom obstruction rather than viewing two arbitrary minimum flats independently.

Three fresh archival routes: [October Mersenne switching trailing-ones and append-01](https://github.com/eliottcassidy2000/math/commit/427adb74eebedb07f9aa9f8a8bb3b8d500c82662) retains the first differing bit when carrying a binary address; here its position forces the three neighboring source pins. [Progression-only Steiner residue recursion](https://github.com/eliottcassidy2000/math/commit/d6f0b8d8026e15b64d0ca0f16a20c909b7943b68) separates cross-fiber and within-fiber obligations, here replaced by the high-bit zeta seam. [Opposite prime endpoint pulses one wheel](https://github.com/eliottcassidy2000/math/commit/740466f59438c622c7cacd138e6bb05c0f067dcb) keeps the two endpoint phases together, rather than certifying pulses independently. The new all-degree exclusion is a rank obstruction to the *shared* affine repair, not an assertion on the complete Gilbreath conjecture.
