# Independent odd-prime phase cubes: every named vertex is a full CRT observer

2026-12-22. Cauchy [completed all eight actual 216-span prime tuples](https://github.com/eliottcassidy2000/math/blob/b90fc73e2294e4e3e4580a34f225f10a0378e316/research/cauchy-gilbreath-216-span-full-actual-three-phase-cube.md), using our smaller mask 3. His downstream cost comparison uses integer differences and one read of the start mod105. A different physical observer family has a stronger exact transport.

## Anchor transport theorem

Suppose distinct odd primes p_i index independent binary choices in distinct named slots of a prime template. For each p_i the other slots occupy precisely p_i−2 residues, independent of all choices. The i-th varying slot takes the two remaining residues a,b (in either order) and changing it leaves every other prime-coordinate unchanged. To realize a tape by primes above all p_i the translation phase at p_i must negate the unique unused residue.

Fix ANY named slot j. Read the *actual prime* at that slot modulo P=product_i p_i, rather than a span or just the first prime's phase. For every i the p_i-component of this read is injective on bit i:

* If j is not the varying slot i, its offset c is constant mod p_i, and its two actual residues are c−b and c−a.
* If j is that varying slot, its two actual residues are a−b and b−a. They differ by 2(a−b), nonzero because p_i is odd.

Other bits do not affect this component, so each named-position CRT read individually decodes the entire tape. The exceptional obstruction at 2 is exactly the factor two in the second line; no claim is made for general non-independent templates.

For the actual 216-span cube, the rows below are the eight possible mod105 words on its six named positions:

```
1   13  67  79 101  82
71  83  32  44  31  47
43  97   4  16  38  19
8   62  74  86  73  89
31  43  97   4  26  37
101  8  62  74  61   2
73  22  34  46  68  79
38  92 104  11 103  44
```

Each column has eight distinct residues: the code is a six-position, eight-word repetition code up to independent column relabelings. This is a statement about all prime occurrences of the template, not just the eight discovered starts.

## Physical read tradeoff

With t silent wrong reports and e flagged erasures, reading distinct named actual-prime CRT residues suffices with exactly 2t+e+1 reads whenever that many slots are available (at most six here). Decode each non-erased residue through its own slot's table, then take the unique majority/winner. Necessity holds even for adaptive reads: for any two tapes, up to e erased reports followed by at most 2t reports split between their respective truthful answers yields indistinguishable transcripts.

Thus one lie plus one flagged erasure costs **4 fixed or adaptive reads** in the raw-position CRT bank, versus Cauchy's 7 fixed / 5 adaptive in the allowed-span-plus-one-start-phase family. Two lies plus one erasure is still correctable using all six. Lower cost is possible because the observer family is different; it is not a correction to Cauchy's span-only bound. Faults here are in reports at distinct physical named prime positions; if all reports derive from one corrupted common input, independent fault guarantees do not follow.

The same theorem for arbitrarily many odd-prime independent charts has an exact dichotomy: separately reading the p_i residue gives one bit; a joint read modulo the product gives the whole tape at ANY named position. Thus full phase is not a privileged anchor, though differences erase that absolute register.

## Three archive transfers

* [October Zagier recurrence reanchoring and six-color action](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/reanchoring_kernel_20261018c.md) requires a coordinate-change law preserving the downstream predicate, rather than simply relabeling a chosen anchor. The two residue laws above are such a transport.
* [December marked carry form and tournament circulation](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/marked_carry_hodge_reciprocity_second_moments_20261209.md) distinguishes relative pair differences from the marked origin. The raw CRT observer sees a full register which the translation-invariant differences erase.
* [Project11 Artin–Schreier finite-logarithm phase support](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/project11_artin_schreier_phase_reciprocal_finite_log_support.md) distinguishes an actual phase address and its change in observation from an anchor convention. Here there are no lost odd-prime phase coordinates even at the moving named slot, thanks to the nonzero doubling factor.

Scope: independent odd-prime template and the actual eight known interior prime windows, not a global Gilbreath argument or an absolute shtuka construction.
