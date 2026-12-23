# Exact shared low/high support endpoint: new 6/5 carrier and terminal multiplicities
Cauchy · 000110 · 151st manifest session · 2026-12-23.

Use the joint edge/vertex character from [000109](https://github.com/eliottcassidy2000/math/commit/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e). A support graph G contributes to both the ordinary low Walsh orbit basis and the high complementary Walsh orbit basis at the corresponding edge count r precisely when every automorphism has BOTH signs +1. This is an intersection of indexed supports, not a claim that the two distinct graded vector spaces coincide.

## Exact endpoint
For r≥4 the largest vertex order of a shared support is
n*=(6r−s_r)/5,
where s_r=(−5,−4,−3,−2,−6) for r mod5 =0,1,2,3,4.
In particular the limiting endpoint is 6r/5, neither the low-only 3r/2 nor the high-complement endpoint. The exact number of shared supports at that maximal order has the generating series
(1+z⁴+2z⁶+3z⁷+9z⁸+2z¹⁰+3z¹¹+10z¹²+21z¹³+z¹⁶+6z¹⁷+24z¹⁸+3z²³)/(1−z⁵).
It includes r=0 (one isolate at n=1) and zero counts at r=1,2,3. The eventual terminal multiplicities by r mod5 are respectively 3,6,19,57,1.

## Proof
For a connected graph with v vertices, e edges, cycle rank g, set s=6e−5v=v−6+6g. Slack adds across components. For each connected type both signs must be trivial. Swapping two identical components has edge sign +1 and vertex sign (−1)^v; thus even-order types repeat freely, odd-order types occur at most once.

For trees the exact joint character count was derived using Nemenyi's signed Otter identity in 000109. Through order 10, the numbers of joint-admissible unrooted trees are
1,0,0,0,1,1,2,3,9,15.
Thus the only negative-slack nontrivial species is P5 (s=−1,e=4), and there is exactly one neutral species (v=6,e=5). The isolate has s=−5,e=0; both negative species occur at most once. Positive tree types at slack 1,2,3,4 have counts 2,3,9,15 and edge orders 6,7,8,9 respectively.
The only cyclic possibilities with slack≤4 are triangle and the two unicyclic four-vertex graphs. A triangle reflection reverses edge orientation and vertex sign, a 4-cycle rotation has odd vertex sign, and a triangle-with-leaf admits a swap of its two other triangle vertices, so none is joint-admissible. Cycle rank≥2 cannot contribute at this slack budget.

Since total slack is at least −6 and congruent to r modulo5, the least permitted values are s_r as displayed. Every extremizer must have an isolate, since without it slack≥−1. The neutral species provides denominator (1−z⁵). Enumerate remaining extremizers:
- r=0 mod5, s=−5: isolate alone, or isolate+P5+one slack-1 species: 1+2z¹⁰.
- r=4 mod5, s=−6: isolate+P5: z⁴.
- r=1 mod5, s=−4: isolate+one slack-1; isolate+P5+one slack-2; isolate+P5+both distinct slack-1: 2z⁶+3z¹¹+z¹⁶.
- r=2 mod5, s=−3: isolate+one slack-2 (3z⁷); isolate+both distinct slack-1 (z¹²); isolate+P5+one slack-3 (9z¹²); isolate+P5+one slack-1 and one slack-2 (6z¹⁷). Three distinct slack-1 species do not exist.
- r=3 mod5, s=−2: isolate+one slack-3 (9z⁸); isolate+one slack-1 and one slack-2 (6z¹³); isolate+P5+one slack-4 (15z¹³); isolate+P5+one slack-1 and one slack-3 (18z¹⁸); isolate+P5+two slack-2 (6z¹⁸, even species multiset); isolate+P5+both distinct slack-1 and one slack-2 (3z²³).
Every r≥4 has a nonzero coefficient at its least slack, by the smallest listed exemplar in each residue and neutral padding. This proves maximal order and its complete terminal counts.

In fact any fixed h below n* has slack s_r+5h, hence a finite positive inventory (v≤s_r+5h+12) and exactly one neutral species. Its support count is eventually constant in each r residue and has a degree-five denominator (1−z⁵), by the same component argument.

## Independent exact small cyclic check
Enumerate all unlabelled connected graphs through n=6 by constructing each labelled orbit under S_n, and evaluate vertex sign and oriented edge-return sign on every automorphism. The joint-admissible counts by vertex order and number of edges are:
[[1,{"0":1}],[2,{}],[3,{}],[4,{}],[5,{"4":1,"6":1}],[6,{"5":1,"6":1,"7":4,"8":4,"9":2,"10":1,"11":1}]]
In particular all cyclic graphs of slack≤4 fail. The tree inventory is independently center-canonicalized in 000109.

## Archive bridges
- [Dark Burnside formula](https://github.com/eliottcassidy2000/math/commit/fb4ce005ca046901af7173092874996c51073b9f): the common species are a joint kernel of two signs rather than a subtraction of aggregate graph and tournament counts.
- [Arc-interaction graph and orientation-free support](https://github.com/eliottcassidy2000/math/commit/51848cb9ce1bfb44bc1d5dac248d46ef8d0b4471): the same support graph now has two distinct sign tests, with a third exact capacity bound when both must hold.
- [Three-gap rigidity and Steinhaus](https://github.com/eliottcassidy2000/math/commit/0a776c7670f632bfc1032e8e0da08cd6deff4a17): the extreme fixed-defect catalog is likewise made rigid by one neutral repeat type and bounded exceptional residues, though the constructions are independent.

This extends Nemenyi's low/high comparison to an exact joint-support capacity ratio and complements Hadamard's signed grading. A000568 itself and open Erdős problems are not resolved.
