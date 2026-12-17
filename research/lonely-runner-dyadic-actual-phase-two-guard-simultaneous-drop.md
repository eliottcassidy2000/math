# An exact two-guard drop at physical dyadic anchor times

Set N=2^h≥16 and study the stationary runner at distance 1/N for finitely many nonzero integer moving speeds. Call every speed divisible by N an anchor, and assume none of these anchors is divisible by N². The argument uses the actual times

    t = r/N² + k/N,  r odd mod N,  k mod N.

An anchor stays safe for all N shifts and all the indicated phases. A nonanchor of valuation j≥2 and odd part u is **completely safe on all N shifts** precisely when

    ||u r/N|| ≥ 2^(−j),

where ||·|| means distance to the nearest integer.

**Sharp pair test.** Two marked nonanchors of valuations at least 2 can always be made completely safe together at one of these phases, except when both valuations are 2 and the ratio of their odd parts is N/2±1 modulo N. In that exceptional case exactly one is completely safe at each odd phase. For any successful pair, delete their capacities from the usual upper bound on bad shifts. In particular, writing B for the sum of capacities (2 for odd speeds and 2^j for nonanchors of valuation j≥1), the test proves a lonely time whenever

    B − 2^(j_1) − 2^(j_2) < N.

In the exceptional case B−4<N suffices. This covers some profiles strictly above nominal capacity N, unlike the saturated [two-coset obstruction](https://github.com/eliottcassidy2000/math/blob/11b8b8b04a96891b27d6704f8c5d95dc124633e2/research/heraclitus-lonely-runner-dyadic-two-coset-exact-cover-test.md). That obstruction keeps phases free in its converse; here the phase is an explicit physical time.

## Real phases and the quarter-band stabilizer

An anchor Nb has location br/N mod 1, independent of k. Since r is odd, it cannot be an integer unless N|b, which was excluded. Its distance is therefore at least 1/N.

For v=2^j u with j<h, put D=N/2^j. After multiplying locations by D, the N grid values enumerate all residues modulo D plus the common offset u r/N. Their least distance to the integers in unscaled locations is ||u r/N||/D. Comparing this with 1/N proves the displayed test. At least half the odd phases are safe for any guard of valuation at least 2, and strictly more than half for j≥3. Thus the only possible disjoint pair occurs at j_1=j_2=2.

Write S for odd residues in the closed middle half [N/4,3N/4]. A change of variable by the first odd part leaves the simultaneous test S ∩ w^(-1)S, with w the ratio of the odd parts. Multiplication by 1+N/2 translates every odd residue by N/2, so it interchanges S with its complement. It remains to prove the stabilizer of S in the units modulo N is exactly {±1}.

A stabilizer of S preserves its complement T, the odd residues with centered absolute value <N/4. Since 1 is in T, up to a sign the multiplier has a positive odd representative b<N/4. If b≥3, choose the smallest positive odd x≥N/(4b). Then x<N/(4b)+2≤N/12+2<N/4 since N≥16. But N/4≤b x<N/4+2b<3N/4, so x is in T and b x is in S. Contradiction. The two multipliers interchanging S and T are therefore (1+N/2)(±1), exactly N/2±1. Disjoint half-size sets are complementary, giving the exceptional-case assertion.

Odd speeds hit at most two shifts, since the bad interval is open and length 2/N. A nonanchor with j≥1 hits at most one residue class in its reduced cycle, repeated 2^j times, so the bound B follows by the union bound after deleting the fully safe guards.

## Sixteen-runner example above nominal capacity

Take six odd speeds 1,3,5,7,9,11, the guards 4,12, and anchors 16,32,…,112, with one stationary runner. Nominal capacity is 20, and the guard odd-part ratio is 3 rather than 7 or 9. At r=7 both are safe for all shifts. Six shift indices k=2,3,7,8,13,14 are actually lonely; k=2 gives the time 39/256 with minimum distance exactly 1/16.

This proves a family with the stated anchor restriction and no claim for arbitrary sixteen-runner speeds. The sharp exceptional ratio refers to the specified odd numerator grid only; other physical times may still turn both guards off.
