# Signed Collatz transports a Fermat prime to a different heptagon phase

2026-11-29. Uses the [same-arc 6·2^m±1 rail](../chanpak_63_group_actions_20261129/PAIRS.md), the independent [strong 7(2^k+1) rail](../session324_busch_inverse_and_gap_structure_20261113/FERMAT_SEVEN_RAIL.md), the [heptagon cubic-field split](../fermat_polygon_chanpak_moore_20261129/README.md), and the [signed Collatz/modulo 37 phase lift](../divisor36_collatz_cubic_lift_20261129/README.md).

## 1. Move a center and a radius independently

Use U_e(x)=(3x+e)/2^v on positive odd x, with e=±1 and v=v₂(3x+e). For fixed minus, this is ordinary accelerated Collatz on negative integers, read in magnitudes. A freely signed word is not a single ordinary Collatz trajectory; when the signs change we change which sheet is read.

Start with the labeled pair M−r,M+r, where M>r>0, M is even and r odd. Use sign e on the upper sheet and −e on the lower sheet. If a=v₂(3r+e) and 2^(a+1) divides M, both valuations are exactly a. Their images are
    3M/2^a − U_e(r),     3M/2^a + U_e(r).
For a finite word of s signs, with A total halvings along the radius trajectory, the condition 2^(A+1)|M guarantees this equality at every step. Thus the center records only 3^s/2^A, while the radius records the actual signed odd dynamics. The formula is a two-variable update, not a statement that Collatz preserves primality or transports tournament orientations.

For r=1, fixed minus keeps radius one with a=1. Start with 2^k±1, k≥3: the positive ordinary branch on the lower endpoint and the negative ordinary branch on the upper magnitude give 3·2^(k−1)±1=6·2^(k−2)±1. The [tournament rail](../chanpak_63_group_actions_20261129/PAIRS.md) supplies a physical flip between those particular images, retaining the same marked arc as m varies. For r=7, start with 7(2^k±1), whose upper endpoint equals 7P when P=2^k+1. The prior strong 7P witness is a different construction, not a number on the 6·2^m±1 rail.

## 2. The seven-radius diamond is a prime-to-prime candidate map

There are two ways to reduce 7 to 1 in two odd steps:
    7 → 5 → 1    signs (−,+), halvings (2,4)
    7 → 11 → 1   signs (+,−), halvings (1,5).
Their composite upper map is the **same affine map**, x↦(9x+1)/64. Its mirror has constant −1. For any k≥7, both itineraries send 7(2^k±1) to Q_±=63·2^(k−6)±1. For P=2^k+1 this gives
    64 Q_+ − 63 P = 1,       Q_+ = P − (P−1)/64.
The vectors (Q_+,P) and (63,64) are a unimodular lattice basis. The fractions Q_+/P and 63/64 have determinant one and are adjacent in the Farey sequence of order P. This is a literal geometry on the candidates, whether or not either endpoint is prime. The lower endpoint has 64 Q_-−63P=−127 instead: the opposite radius sheet is not the same Farey boundary with P fixed.

The fixed-sign controls see different features. On the plus sheet 7→11→17→13→5→1 costs 11 halvings; the center becomes 1701·2^(k−11) for k≥12. On the minus sheet 7→5→7 is the familiar negative two-cycle in magnitudes; each circuit retains radius seven and scales the center by 9/8 while dyadic depth remains. The coefficient 1701=7·3^5 is the odd center also seen in the prior two-exit threshold, but this arithmetic transport does not itself preserve openings of tournament arcs or yield those exits. See [Lagarias, §2.6](https://cecm-wayback.dcr.sfu.ca/organics/papers/lagarias/index.html) for the negative cycles.

**Frobenius change.** If k=2^i and P is prime, P is 3 or 5 modulo 7 because 2 has order three. Each residue has order six in the full cyclotomic group. Thus P is inert in Q(ζ₇) and in its real cubic K₇. In contrast Q_+≡1 and Q_-≡−1 mod 7. Whenever either is prime it splits completely in K₇: the plus side has identity Frobenius even in Q(ζ₇), the minus side has complex conjugation there. This separates two primes that match on the real heptagon. The criterion is the standard [cyclotomic Frobenius rule](https://www.numdam.org/item/10.5802/pmb.a-56.pdf). In a 7R-gon with a Fermat flank R this is the readout on its cubic factor; it says nothing about the Frobenius in the other factor.

Examples:
- P=257 gives Q_-=251 prime and Q_+=253=11·23.
- P=65537 gives Q_-=64511=31·2081 and Q_+=64513 prime. The latter is an actual prime-to-prime Farey step from an inert prime to a completely split prime.
- The map is not a primality test. For i≥3, 11 divides Q_+ exactly when i≡3 mod 4, and 23 divides Q_+ exactly when i≡3 mod 10. To see this, either prime requires 2^(2^i−6)=4 in its field. The respective orders of 2 are 10 and 11; reducing the exponents gives the stated classes. This can obstruct the output even if an input is prime.

In addition, k is even and j=k−6 is even for these Fermat indices. Writing Q_±=7(3·2^(j/2))²±1 shows every prime divisor of Q_+ splits in Q(sqrt(−7)) and every prime divisor of Q_- splits in Q(sqrt(7)). These two *quadratic* splitting statements concern factors even when the output is composite; the earlier real-cubic statement concerns the prime output itself.

## 3. All prime radii that can give a unimodular landing

Let r≠3 be an odd prime. Ask when a signed radius itinerary from r to 1 can yield a Farey determinant of absolute value one when lifted from rP with P=1+2^k and k>A. Since the destination is at radius one, the determinant necessarily equals 2^A−r3^s. The following complete list concerns the determinant condition with actual signed itineraries, not automatic primality of the landing.

**Determinant +1: precisely r=5,7.** Modulo 3 forces A even. Factor
    (2^(A/2)−1)(2^(A/2)+1)=r3^s.
Apart from A=2, which gives no eligible r, the two odd factors are coprime and both exceed one. One must be r and the other 3^s. If 2^h−1=3^s, then h is even and factoring again forces the factors 1,3, so h=2,s=1 and r=5. If 2^h+1=3^s with h≥3, reduction mod 8 makes s even and the two powers of two 3^(s/2)±1 differ by two, so they are 2,4; hence h=3,s=2,r=7. The smaller exponents give no extra r. Both are physical signed words: 5→1 uses plus with four halvings, and 7 has the diamond above.

**Determinant −1: precisely r=19 or r=(2^ℓ+1)/3 prime for odd prime ℓ≥5.** Here A odd and s=v₃(2^A+1)=1+v₃(A). Write A=3^j t with 3∤t. Splitting 2^A+1 into 2^t+1 and the successive factors X²−X+1, X=2^(t3^i), each successive factor has exactly one 3 and gives a nontrivial quotient unless X=2. If t>1 and j≥1, both the initial factor and a later factor contribute nontrivial quotients, contradicting primality of r. If t=1, j=2 gives 513=27·19, j≤1 gives no prime, and j≥3 gives another nontrivial factor beyond 19. For j=0 and t>1, composite t would split 2^t+1 at a proper odd divisor; removing the unique 3 still leaves both factors greater than one. So t=ℓ is prime, and each prime r on that formula goes directly to 1 by the minus step (3r−1)/2^ℓ. For r=19 there are four signed three-step words with nine halvings, including 19→7→5→1 and 19→29→43→1.

Consequently the two contraction ratios 15/16 and 63/64 and the expanding ratios 513/512 and (2^ℓ+1)/2^ℓ form the full prime-radius unimodular list. The contraction cases are unconditional and the expanding prime formula is conditional only on its individual primality test; infinitude is not claimed. This classification uses a strict geometric criterion rather than selecting all coincidences between integers.

## 4. The arithmetic geometry does not automatically construct a flip

The heptagon phase change and the Farey determinant are theorems about integer labels. A physical same-arc rail for the new pair 63·2^m±1 is a separate target. As a finite control, search.cpp exhausts all fixed-Hamilton-frame boards through order eight, then every candidate reversed arc from 125 to 127 and every unchanged marked site. The two-visit condition for a single expandable site is that its directed triangles have a common vertex other than it; the condition is vacuous if none exist. This follows from the [two-run cut criterion](../chanpak_midpoint61_latin_20261125/SEAM.md). Counting after replacing the site by two ordered twins gives the unique linear continuation, since one-run coefficient is H and two-run coefficient is multiplied by 2^m−2. No candidate achieves 251↔253 at m=2 under this guard (125 and 1,500 lower frame boards at orders 7 and 8). This excludes that small unshifted architecture only, not larger cores, other offsets, or general unit crossings.

Run python3 replay.py for the signed lifts, examples, words and congruences. Compile search.cpp with c++ -O3 and run with first argument 5, 6, 7 or 8 for the marked-construction control.
