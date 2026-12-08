# 19, 20, 21: prime-square lifts, aliquot returns, and a missing tournament edge

This merges the [19–20–21 atlas](../bridge_19_20_21_symmetry_grammar_20261204/README.md), [Ramanujan's omitted host and its joint clocks](../snaky_nineteen_ramanujan_clocks_20261207/README.md), [the incoming graph at 22](../aliquot20_degree_definability_20261207/README.md), and [the almost-perfect/Chan–Pak rails](../session260_quasiperfect_chanpak_20261111/arithmetic/RESEARCH.md). Write σ for divisor sum, s=σ−id for aliquot sum, and c=s−1 for the sum with the unit divisor removed (only used on inputs >1). The open [Chan–Pak claim](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) concerns all other odd counts; the omission of 7 and 21 is known ([THM-1370](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)).

## 1. An exact arithmetic chain and an inverse classification

For any prime p, σ(p)=s(p²)=p+1. In particular
    19² →[s] 20 →[c] 21 →[s] 11.
The adjacent labels are thus not just shared numbers. Also σ⁻¹(20)={19} and σ⁻¹(21)=∅. For σ(n) in {20,21}, each prime-power factor's σ must divide the target. Testing the only possible local factors ≤21 leaves σ(2)=3, σ(4)=7, σ(3)=4 and σ(19)=20 that divide at least one target. The 4 cannot combine with 5 (no such local factor); the 3 and 7 cannot combine since both come from the same prime.

**Exactly two prime-square routes to the Chan–Pak holes.** Over all primes p,
    c(s(p²)) ∈ {7,21} iff p∈{19,37},
and both hit 21, never 7:
    361 →[s] 20 →[c] 21,
    1369 →[s] 38 →[c] 21.
Indeed s⁻¹(8)={10,49} and s⁻¹(22)={20,38}; only in the latter fibre does subtracting 1 give a prime (19,37). To make the small fibres exhaustive, if s(n)=m>1 then n is composite. If p is its least prime factor, p≤n/p and 1+n/p≤m, hence n≤(m−1)². The exact replay checks those entire ranges and reproduces s⁻¹(11)={21}, s⁻¹(20)={34,361}, and s⁻¹(21)={18,51,91}. The two sources 20 and 38 both hit the same destination, but only 20 has excess +2: s(20)−20=2, whereas s(38)−38=−16. The old depth-two incoming chart also distinguishes them (two parents versus one). Thus requiring the near-perfect marker picks **19 uniquely** inside the prime-square return fibre.

The two odd preimages of 21, 51=3·17 and 91=7·13, show a second exact role for 20. For distinct odd primes p,q, s(pq)=p+q+1. The two Goldbach splittings of 20 into distinct odd primes give precisely these two semiprime sources. Thus 21 is genuinely an aliquot output even though its tournament fibre is empty. No universal Goldbach claim follows.

## 2. What the 19 layer does to a general address

For a prime p not dividing m,
    s(pm)=(p+1)s(m)+m.
So for p=19 the coefficient is 20; the difference s(19m)−20s(m) recovers m and the congruence s(19m)≡m mod20 retains its address. This exact inverse depends on the named prime layer and coprimality, not a single unmarked output.

On N=293318625600 with m=N/19, the identity is literal. Adding 19 doubles the divisor count (2520→5040), multiplies σ by 20, and multiplies σ/n by 20/19. Removing it does not change either full Fibonacci or full marked Pell period, as in the [joint address table](../snaky_nineteen_ramanujan_clocks_20261207/README.md). “Same clock” didn't mean “same divisor information.” Ramanujan's historical omitted record is documented in [Berndt's account](https://rexresearch1.com/RamanujanMathLibrary/Ramanujan%20Notebooks4Berndt.pdf#page=32); no claim is made about why he missed it.

Here is an absolute neighbor check rather than a phase coincidence. For prime p with p≠2,5, s(20p)=22p+42. For prime q with q≠3,7, s(21q)=11q+32. The two rails never collide (different residues mod 11). Their outputs differ by +1 in the order 20p,21q precisely when q=2p+1. The nearest p=19 would require q=39, composite and sharing a factor with 21; putting it into the physical formula gives s(819)=637, not 461. Changing the source succeeds: s(380)=460 and s(3·457)=461, with 457 prime. In general if 22p+39 is prime, this same changed-core rule gives a source for s(20p)+1. It is an exact conditional rule, not a supply theorem for primes in that linear progression.

## 3. The Mersenne factor is forced by dyadic depth, not a free choice

If n=2^a m, a≥1, m odd, has excess 2δ with δ odd, then
    σ(n)/2 = n+δ = (2^(a+1)−1) q,  q=σ(m)/2,
    q ≡ 2^a−δ (mod 2^(a+1)).
The first identity is multiplicativity. For the second, n≡2^a and the Mersenne factor is −1 modulo 2^(a+1). In the excess-two row (δ=1), q is positive odd and is therefore exactly
    q=2^a−1+2^(a+1)ℓ,   m=(2^(a+1)−1)(2ℓ+1)−2,  s(m)=2ℓ+1,
for some integer ℓ≥0. This is a genuine inverse coordinate: among possible sources, the desired ℓ tells us the exact m and the remaining aliquot guard. It cannot make that guard true.

Three consequences for the [open all-even extension](../session260_quasiperfect_chanpak_20261111/arithmetic/RESEARCH.md#positive-closure-the-entire-neighboring-family-is-decided):
- q is itself a Mersenne number exactly when ℓ=0 and its exponent is a. Compare the residue of 2^b−1 as b runs below, at, or above a. This forces m=2^(a+1)−3 and s(m)=1, so the previously closed prime-core Mersenne-product family is precisely this slice, not a generic factorization of exotic sources.
- Among all even excess-two sources, q=7 occurs only at n=104 (a=3, m=13); q=21 never occurs. For 7 the congruence forces a=3 and the first identity then gives 104. For 21 the only residue-compatible a is 1, forcing m=31, but σ(31)/2=16. This rules out a hidden second 21 on the half-σ side, not the actual sevenfold issue from the **outer** Mersenne factor when a=2.
- At a=2, the exact remaining sevenfold coordinate is q=3+8ℓ with s(5+14ℓ)=2ℓ+1. The known hole comes from ℓ=0 alone: 20 has q=3 and output 7·3. At larger ℓ the guide is a marked arithmetic requirement on which sevenfold witnesses would be useful.

**Opposite rail, no holes.** For an odd prime core and deficit two (δ=−1), m=2^(a+1)+1 and the target σ(n)/2=n−1 is (2^a+1)(2^(a+1)−1). Every formal product on this rail occurs as a tournament count, for all a≥1, without assuming the prime guard. At a=1 use 9 (join two directed triangles); at a=2 use the literal 35 witness checked in the script. For a≥3, the two factors come from reversing the long chord on a transitive tournament and the [Fibonacci fan of THM-4748](../../../01-canon/theorems/THM-4748-two-reversed-arcs-exact-path-counts-the-seven-mod-eight-lines-and-the-mersenne-side-three-arcs-from-transitivity.md), respectively, then ordinal join. The long chord yields the natural path plus one path per subset of its a interior vertices assigned before the backward chord, giving 1+2^a. This pairs with the older excess-two theorem “only 21 missing” for that formal rail, but actual divisor equalities on either rail still require its own prime check. At a=2 the deficit-side odd core is 9, so the formal count 35 is not σ(36)/2. Compare [the earlier three-way prime chart](../aliquot20_fermat_mersenne_sandwich_20261205/README.md).

## 4. On one six-vertex board: 19, 20, 21 at different legalities

Begin with the archived [one-digon 21 witness](../session234_digraphs_20261109/PROOFS.md), whose only reciprocal pair is {0,3}. Mark the extra arc 0→3 and the ordinary arc 1→5. The exact lists of Hamilton orders using them are
    0→3: 124503, 125034;
    1→5: 150234.
The lists are disjoint. Keeping 1→5 and removing 0→3 leaves a genuine **tournament with 19**. Restore 0→3 to get **21** in a semicomplete digraph, or restore it and delete 1→5 to get **20** in a digraph with a missing pair as well as the reciprocal pair. With both removals the fourth corner is 18. Thus the two toggles give a literal additive square, and their named path-use lists explain why. Joining with any tournament having H=h scales every corner by h; this does not restore the tournament condition at the three nongenuine corners. The analogue to [Snaky's named fork](../snaky_ordered_words_and_fork_cards_20261207/README.md) is the list of actual uses, not adjacency of counts alone.

The boundary lesson is exact across the three lenses. One marked prime doubles a divisor inventory without changing its global clocks; an aliquot return can be the unique near-perfect source of a forbidden total; a path count at that total only appears in the displayed six-vertex square after the allowed arc grammar is changed. The finite and all-order results here do not assert a Chan–Pak selector.

## Replay

Run node check.js for exhaustively bounded small aliquot fibres, the 460→461 changed-core example, the entire six-vertex toggling square and its literal path lists, and small checks on both physical power rails.
