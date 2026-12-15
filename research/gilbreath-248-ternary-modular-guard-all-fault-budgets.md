# Ternary modular reads give the exact small-alphabet fault frontier

Use the [combined 248-gap guard envelope](https://github.com/eliottcassidy2000/math/blob/74f8cc3e64fa3a05bb5c98dd1fe438aa1a4079ec/research/gilbreath_248_guard_combined_envelope_additive_price_20261215.md) and [Littlewood’s six-site failure projection](https://github.com/eliottcassidy2000/math/blob/12fc27b4227dedf90da38d60351ba219e3588aa3/research/gilbreath_248_guard_modulus_six_certifies_without_exact_pins.md). This is verification of the actual passing row against every failing completion; safe alternatives can be rejected. Deficits at offsets 16,17,40,41,42,98, in units of four, are denoted a,b,c,d,h,f respectively.

With each linear modular read allowed modulus at most **three**, the exact fixed cost at required reference distance D is
```
b(D) = ceil(4D/3).
```
The exact adaptive cost with e wrong replies and s erasures is therefore **ceil(4(e+1)/3) + e + s**, by the [general adaptive reference identity](https://github.com/eliottcassidy2000/math/blob/a1a75faa01567b2f8b39a9854be30a9264ef47f3/research/gilbreath-248-three-flag-adaptive-all-fault-budgets.md). That identity uses only equality with a known reference answer and holds for a mixed modular alphabet as well. A fixed bank costs ceil(4(2e+s+1)/3). In particular there are exact four- and six-read adaptive strategies against one and two wrong replies, respectively. These two adaptive minima stay exact even if moduli four and five are also allowed.

The same low-budget bank was found in parallel by [Euclid](https://github.com/eliottcassidy2000/math/blob/d1ad9c493a6f5f6515e04bbb4dd766260b61e891/research/gilbreath_248_combined_guard_ternary_modular_fault_bank.md); the four-witness bound below closes the entire mixed-binary/ternary distance frontier.

## Upper bound, using only modulus three

Keep x=a+f mod 3 and y=d mod 3. The full guard passes whenever x=y=0: x=0 implies a=f=0 since a,f are bits, and y=0 excludes the deep failure d=5. More directly, each failure in the cited projection has f=1, or both a=b=1, or the deep event d=5; each makes (x,y) nonzero. Four query forms x, y, x+y, x−y detect each nonzero pair in exactly three places. Use full four-form blocks and, for residual distance one or two, respectively two independent forms or three distinct projective forms. This yields ceil(4D/3). Every form is one positive weighted interval followed by reduction: take [16,98], and replace any zero coefficient by 3 and any negative coefficient by its positive residue modulo 3.

## Four actual failure witnesses bound even mixed binary and ternary reads

All unlisted heights stay at their reference values. In these coordinates take
```
W       = (0,0,5,5,6,0)  deep failure
F       = (0,0,0,0,0,1)  satellite failure
F+W     = (0,0,5,5,6,1)  satellite failure
J       = (0,0,1,1,0,1)  satellite failure.
```
The last three all fail because the +98 descent is insensitive to these earlier deep sites. The deep failure for W is an explicit witness in the combined-envelope proof. In F3 these four vectors trace the four projective lines in the plane spanned by F and W, since J=F+2W mod 3. A linear ternary observation cannot separate all four from zero. In F2 the first three satisfy W+F=(F+W); a binary observation cannot distinguish zero from all three. Thus a single read of either modulus separates at most three of the four witnesses. Counting D separations for each failure gives 4D/3. This argument allows any coefficients and does not assume the observers annihilate nuisance heights.

The six-residue theorem rules out any single observation separating all failures if the modulus is at most five. Consequently for an alphabet bound of five (or four), b(D)≥D+1 for D=1,2,3, since with only D queries each would have to separate every failure. The ternary construction attains these three floors. For larger D this does not claim optimality at modulus ceilings four or five.

These are finite observer budgets under the supplied height constraints, not estimates for actual prime gaps, and neither the two ternary coordinates nor the four test rows decode the full guard report.

The projection and witness arithmetic were checked on all 1,476 failing projected tuples and all 64 binary and 729 ternary coefficient vectors.
