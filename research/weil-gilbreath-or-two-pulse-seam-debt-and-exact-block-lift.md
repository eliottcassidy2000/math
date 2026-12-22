# Two-pulse OR moments: mandatory physical seam and an exact all-depth block lift

22 December 2026. Starting from [Euclid's second-weight obstruction](https://github.com/eliottcassidy2000/math/blob/64b339f062c538cfd6f33120165006c64f5b542b/research/euclid-gilbreath-or-two-pulse-second-weight-obstruction.md), [Shannon's all-degree count and odd-pair flat obstruction](https://github.com/eliottcassidy2000/math/blob/5920519db753a2d0a709fbcb7ee5cb03a96628a6/research/shannon-gilbreath-two-pulse-all-degree-feasibility-count-odd-flat-exclusion.md), and Hardy's matching 128-slot census. Here is an exact recursive result without re-running affine-flat searches at every depth.

Notation: f binary on 2^k physical sites, h=Zf its subset-zeta transform. OR admissibility forbids interior 010; degree-s parity moments pin h at addresses with ≤s missing bits. This is the necessary prime-mod-3 residue model, NOT an actual prime-height theorem.

## 1. A crossing necessarily spends the physical seam

Write N=2L, f=(u,v), w=u XOR v, h=(Zu,Zw). Suppose the two marked pulses are x<L and y≥L, with x odd. For every moment-compatible completion of degree s≥2, u has the degree-(s−1) moments of delta_x: multiply the lower-coordinate test polynomial by 1+the high binary bit. In particular its total parity is one and its bit-zero moment is one. Hence at the end of its zeta image
```
h[L−2]=0, h[L−1]=1.
```
The OR condition therefore forces h[L]=1. Equivalently w[0]=1, so exactly one of f[0], f[L] is one. A lower half alone is infeasible with a closed right endpoint, even if its moment syndrome is feasible with the ordinary open endpoint. This seam debt applies to **every** completion, not only minimum repairs. For equal lower addresses of the two pulses, w has all degree-s moments zero. Thus w has weight at least B=2^(s+1), by its nonzero bit at 0 and the Reed–Muller minimum distance. The precise split cost is wt(w)+2 wt(u outside supp(w)), so a B+2 repair in that family either has a minimum flat w and one extra off-flat lower pulse, or a higher-weight w. At s≥2 the weight gap excludes the second possibility whenever B+2<3B/2 (and s=2 also satisfies 10<12). Thus every B+2 repair there pays exactly one off-flat pulse.

For the six first quadratic second-weight cases at N=32 and the six cubic at N=64, exhaust all XORs of two affine d-flats (d=s+1) meeting in 2^(d−2) points, deleting both named pulses. This describes the whole minimum fiber: the classical [Kasami–Tokura weight theorem](https://doi.org/10.1109/TIT.1970.1054545) at the second weight gives the symmetric difference of two such flats. Deduplicate by actual correction mask. Every minimum completion has the mandatory seam 011, not just the samples in Euclid's file; the fourth site is also 1 throughout the quadratic list, and in five of six cubic cases. Counts below use exact physical addresses, not affine-orbit counts.

| N/s | pair | all minimum | seam 0111 | seam 0110 | closed-left minimum |
|---|---|---:|---:|---:|---:|
| 32/2 | (1,17) | 83 | 83 | 0 | 83 |
| 32/2 | (5,21) | 69 | 69 | 0 | 69 |
| 32/2 | (9,25) | 88 | 88 | 0 | 88 |
| 32/2 | (13,26) | 25 | 25 | 0 | 25 |
| 32/2 | (13,29) | 67 | 67 | 0 | 67 |
| 32/2 | (13,30) | 31 | 31 | 0 | 31 |
| 64/3 | (7,36) | 84 | 69 | 15 | 72 |
| 64/3 | (7,39) | 18 | 18 | 0 | 14 |
| 64/3 | (7,40) | 34 | 34 | 0 | 28 |
| 64/3 | (23,52) | 35 | 35 | 0 | 34 |
| 64/3 | (23,55) | 24 | 24 | 0 | 24 |
| 64/3 | (23,56) | 37 | 37 | 0 | 35 |

Here 'closed-left' means h0 is zero or h1 is one. All h have even total pulse parity and therefore h[N−1]=0.

## 2. A cost-preserving prefix lift

Let p=delta_x+delta_y on L=2^ell sites. Suppose its minimum admissible completion f has a closed left endpoint, as defined above. For ANY k≥ell and common high address a<2^(k−ell), shift the support (not the transformed h) by aL. The new two-pulse syndrome is x+aL,y+aL. All its degree-s moments agree: restrict any polynomial to the fixed high address a. The new zeta image is a copy of h in every block b with b containing a, zero in all other blocks. Since h ends in zero and has a closed left endpoint, every joining seam is safe, so the original weight is attained.

Conversely any admissible completion on the large cube projects to the lower ell bits by summing all high slices modulo two. Projection cannot increase weight, retains every degree≤s low moment, and its zeta image is exactly the *last* L-site block of the large h (fix every high zeta coordinate to one). A contiguous block of an OR-admissible word is OR-admissible with open endpoints. Thus the old minimum is a lower bound regardless of the completion's high bits. Combining proves **equality** for every common-prefix lift with a closed-left minimum. This is not a claim of arbitrary different-prefix equality or that every minimum can be placed inside the first block.

I independently searched ordinary and closed-left minimum-flat repairs for every feasible pair in the 16/32/64 quadratic and 32/64 cubic tables. Every reachable minimum-flat optimum (including already-valid pairs) has a closed-left witness: 60,250,1019,195,749 pairs respectively. For the 37 quadratic and six cubic remaining second-weight cases on the 64-site board I found closed-left two-flat certificates for every pair. The six N=32 second-weight cases also have such certificates (all their minima are closed-left by the table above). Thus for *every* pair in the same 64-site aligned block of any 2^k-site word, k≥6, its minimum equals the corresponding 64-site spectrum (including impossible cases, by projection). In particular each 64-site block contributes exactly **37** distinct quadratic weight-ten cases and **six** cubic weight-twenty-two cases, at every depth. There are at least 37·2^(k−6) and 6·2^(k−6) respective second-weight cases without any further search. This addresses the all-depth recurrence restricted to shared high prefix; cross-prefix pairs remain open.

## 3. Complete closed-left 64-site second-weight certificates

Hex masks, least significant bit physical address 0. Each completion equals the XOR of the two listed flat indicators and the two marked points. The masks verify the lower bound and construction from the classical minimum-flat census and weight gap. (In the finite minimum-flat check, list every reduced echelon direction and every coset once; classify candidate weight B−2/B/B+2 by marked intersection and evaluate actual zeta image and left closure separately.)

| degree | pair | completion | flat F | flat G |
|---:|---|---|---|---|
| 2 | 1,17 | 418014d5 | ff | 41821428 |
| 2 | 1,33 | 4180000014d5 | ff | 418200001428 |
| 2 | 1,49 | 41800000000014d5 | ff | 4182000000001428 |
| 2 | 5,21 | 904009d9 | ff | 90600906 |
| 2 | 5,37 | 9040000009d9 | ff | 906000000906 |
| 2 | 5,53 | 90400000000009d9 | ff | 9060000000000906 |
| 2 | 9,25 | 8055d50 | ff00 | a05a050 |
| 2 | 9,33 | fa0800000805 | f00000000f00 | a0a00000505 |
| 2 | 9,41 | 85000005d05 | ff00 | a500000a005 |
| 2 | 9,57 | 400000810018d900 | ff00 | 4200008100182400 |
| 2 | 13,26 | 20819d18 | ff00 | 24814218 |
| 2 | 13,29 | 8050d505 | ff00 | a0500a05 |
| 2 | 13,30 | 2090d909 | ff00 | 60900609 |
| 2 | 13,37 | 4800012e009800 | f00f000 | 48002121004800 |
| 2 | 13,45 | 80500000d505 | ff00 | a05000000a05 |
| 2 | 13,58 | a10000000000d055 | f00f | a50000000000005a |
| 2 | 13,61 | 805000000000d505 | ff00 | a050000000000a05 |
| 2 | 13,62 | 209000000000d909 | ff00 | 6090000000000609 |
| 2 | 17,33 | d55580000 | 55aa0000 | f00f00000 |
| 2 | 17,49 | 80005005d0050 | ff0000 | a000500a00050 |
| 2 | 21,37 | 9000004009d00009 | ff00000 | 9000006006000009 |
| 2 | 21,53 | 80000500d50050 | ff0000 | a00005000a0050 |
| 2 | 25,41 | 8055d500000 | ff000000 | a05a0500000 |
| 2 | 25,57 | 80000055d000050 | ff000000 | a000005a0000050 |
| 2 | 26,45 | 8050f1050000 | ff000000 | a0500a050000 |
| 2 | 29,45 | 508000d5000005 | ff000000 | 50a0000a000005 |
| 2 | 29,46 | a0001000d0050005 | f00f0000 | a0005000000a0005 |
| 2 | 29,58 | 200000819d000018 | ff000000 | 2400008142000018 |
| 2 | 29,61 | 80000050d5000005 | ff000000 | a00000500a000005 |
| 2 | 29,62 | 20000090d9000009 | ff000000 | 6000009006000009 |
| 2 | 30,45 | 3108008088014010 | 33000000cc000000 | 208208004014010 |
| 2 | 33,49 | 418014d500000000 | ff00000000 | 4182142800000000 |
| 2 | 37,53 | 904009d900000000 | ff00000000 | 9060090600000000 |
| 2 | 41,57 | 8055d5000000000 | ff0000000000 | a05a05000000000 |
| 2 | 45,58 | 20819d1800000000 | ff0000000000 | 2481421800000000 |
| 2 | 45,61 | 8050d50500000000 | ff0000000000 | a0500a0500000000 |
| 2 | 45,62 | 2090d90900000000 | ff0000000000 | 6090060900000000 |
| 3 | 7,36 | 9096f8060600679 | ff00000000ff | 909909060600606 |
| 3 | 7,39 | 1414720d41412758 | f00f00000ff0 | 1414828241412828 |
| 3 | 7,40 | 9999fe0000006619 | ff00000000ff | 9999000000006666 |
| 3 | 23,52 | 896600554c3355 | cccc3333 | 99660099000066 |
| 3 | 23,55 | 22084411775d1144 | ffff0000 | 2288441188221144 |
| 3 | 23,56 | 980066000019ff99 | ffff00 | 9900660000660099 |

## Three fresh cross-domain archives

- [Lexicographic integer block lift](https://github.com/eliottcassidy2000/abstract-structures/blob/85ae7c681bc21c9b49aac3b3ed48ee1726858fa8/abstract-concepts/lexicographic-cut-shape-stock-integer-period-lift.md): retained mask-9 quotas need a block tight for both objectives. Here a repair must be optimal AND left-closed; an open-end minimum alone does not safely repeat.
- [Perpendicular tournament seam and integral duality](https://github.com/eliottcassidy2000/math/blob/74669a6f35b31281867ca51f79d8853f6a54083f/05-knowledge/results/tournament_perpendicular_seam_trace_and_integral_duality.md): straight and reversed middle-shore registration give different compositions. Here selecting the terminal high-address zeta block rather than an arbitrary high-address projection is the exact contraction, and the physical seam cannot be silently erased.
- [Three-hidden-cell periodic Rule30 collision](https://github.com/eliottcassidy2000/math/blob/df3f1c118a0345b938c64ddf184a47f268d8ab77/05-knowledge/results/hardy_rule30_three_hidden_cells_periodic_global_collision_20261211.md): extends local consistency into an actual spatially periodic orbit rather than assuming free external boundaries. The new lift similarly proves all seams are valid in the literal OR image, but does not transfer a Rule30 prize result.

Scope: exact necessary residue-model minimum for aligned same-prefix families at every depth. The prime comparison sign, height and actual consecutive-prime occurrence remain unproved.
