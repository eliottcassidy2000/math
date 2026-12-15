# Individually feasible wheels can jointly ban every coprime scale

In the [all-width entrance classification](https://github.com/eliottcassidy2000/math/blob/3d476c9f8efcfa9ab60bec9f31eb3adf4628fc3d/research/gilbreath-sharp-tents-all-width-entrance-obstruction.md), fix a prime torsion parameter q≥53 and a scale s coprime to 15. Varying the unit entrance u spans all eight phases r=s/u mod 15. Six are always forbidden. The two others, r=4,11, are both self-inverse. Therefore:

* For q≡1,13,17 mod 30, no coprime scale is admissible even with the entrance unmarked. This rules out every prime-power scale with base prime >5 in these widths.
* For q≡7,11,19,23,29 mod 30, exactly the two entrances u≡4s,11s mod 15 survive the joint 3×5 test. If s is a square, these two entrances are {4,11} for s≡1 and {1,14} for s≡4.

This is genuinely a joint obstruction. For any normalized residue modulo 3, its CRT mate zero modulo 5 survives the all-width classification. Reducing its witness modulo 3 gives a sign word for the single 3-wheel. Conversely, a CRT mate zero modulo 3 gives a witness for every normalized residue modulo 5. The two wheels individually admit some sign word at each normalized entrance. When the joined phase is forbidden, the two sign-word languages are disjoint. The obstruction is not a failure to glue translations once a common word is chosen: if both wheel tests pass for the same word, CRT glues the translations.

The bans apply to prime tuples starting above 5, consecutive or not. A surviving phase gives only a local unit witness, not a prime packet or a conclusion about Gilbreath's conjecture.
