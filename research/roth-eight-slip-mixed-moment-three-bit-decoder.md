# The mixed-parity eight-slip decoder needs only three bits

The [modulo-32 lift certificate](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md) can be compressed to a closed test before applying it. Write Z, W and U for the first three power sums of eight integers. A triple of 2-adic targets is realized by a packet with both parities **if and only if**
```
Z ≡ W ≡ U (mod 2),
if W ≡ 0 (mod 4), then U−Z ≡ 2−W/2 (mod 4).
```
The latter uses W modulo 8. For a rectangular precision request, test whether its known bits admit completion to these three-bit conditions. The same-parity recursion from the linked paper is untouched.

Necessity is analytic. When W≡0 mod 4, the number of odd entries in a mixed packet must be four. If b of the four even entries are 2 mod 4, then W≡4+4b mod 8 and U−Z≡−2b mod 4; eliminating b gives the condition. The parity condition is immediate. The formula accepts 112 triples modulo 8: each odd W has 16, each W≡2 mod 4 has 16, and each W≡0 mod 4 has 8.

For sufficiency, there are 112·4³=7,168 triples modulo 32 satisfying these necessary conditions, exactly the number certified in the previous paper to have mixed representatives with at least three distinct classes modulo 4. Since no other triples can have mixed representations, the two sets coincide. Each such representative then lifts jointly to any given exact 2-adic targets by the prior Newton step. Thus the present test is a closed criterion, with computational sufficiency inherited from the fixed certificate, not an independent replacement for that proof. To construct a packet rather than decide existence, use the original backtracking table for its Newton seed.

Compare [mixed-length jets](https://github.com/eliottcassidy2000/math/blob/6bfe83477462fef5c37c3ca45e4e9737983b878c/research/ramanujan_roth_coset_jet_mixed_precision_exact_reduction_20261215.md): uneven readings are first combined on one named target, rather than assigning each moment its own tape. The [residue tree](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision), [filtered grid translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md), and [problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) separate the decision mask from the lifting seed. The [32 ledger](https://github.com/eliottcassidy2000/numerology/tree/main/32) is an archive cue only. No inference to the full Roth terminal space or Gilbreath's prime gaps is made.
