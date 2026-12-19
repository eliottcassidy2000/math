# Fixed non-singleton prefixes give additional synchronized sevenfold rays

[Riemann's uniqueness test](https://github.com/eliottcassidy2000/math/blob/e28b4c48d11dcd99f5a9f07dd5fe078d80f05470/research/riemann-chan-pak-unique-synchronized-sevenfold-common-tail-ray.md) applies to single-bit prefixes before the increasing zero spacer. The [common-tail word law](https://github.com/eliottcassidy2000/math/blob/880ea4c440ba5a35d87fa7c505ebe9799a03a968/research/chan-pak-two-back-edges-shared-endpoint-exact-seven-lane.md#any-number-of-reversals-at-a-common-tail-a-two-sided-limiting-shape) gives a broader exact splice.

Let u begin and end at 1, and v begin at 1 and end at 0. Let V(u) be its ordinary binary value and W(v)=Σ_(v_j=0)2^(j−1) with j numbered from the left. For r≥1 put w=u 0^r v. Then
```
H(w)=V(u)(1+W(v))·2^r + H(u)+H(v)−V(u).
```
The zero spacer adds V(u)(2^r−1)+1, leaves zero as the previous bit, and shifts the numerical prefix to V(u)2^r. Each zero in the suffix reads a power-of-two copy of that prefix; the previous bit at the seam contributes nothing. This gives the formula. The matching test for two splices is consequently exactly two coefficient equations. The extra factor V(u) in the slope explains why the single-bit uniqueness result does not apply.

These splices give exact synchronized p_r and 7p_r for every r≥1:
```
p_r            u       v       U          V
63·2^r+1       1001    100     10101      11010
35·2^r+3       101     100     111        101110
945·2^r−11     101101  11010   10010011   110010
209·2^r+7      1011    10110   10011      1100110
51·2^r−5       10001   10      110011     100
```
The 945-ray is [Abel's equal-budget construction](https://github.com/eliottcassidy2000/abstract-structures/blob/876106d56c6b22e5ea118345e4052472e8608ead/abstract-concepts/chan-pak-common-tail-equal-reversal-sevenfold-rays.md). For r≥3 the first four rays live respectively in residues 1,3,5,7 mod 8. Each has a verified prime there: r=4 gives 1009 on the first; r=3 gives 283 and 7549 on the next two; r=7 gives 26759 on the fourth. All boards are strong by their first and last digits. The additional 51-ray starts with 97 and 199 as prime smaller counts. This proves infinitely many synchronized integer count pairs in each of the four residues, but does not prove infinitely many prime pairs in any ray.

The fixed splice coefficients are the same two readings as in [the local Ferrers score](https://github.com/eliottcassidy2000/math/blob/eb53a560ac888c4adba1eb999a620cb33588527b/research/chan-pak-common-tail-ferrers-defect-local-formula.md). Contrast [the rigid five-to-seven shell](https://github.com/eliottcassidy2000/abstract-structures/blob/8f48c2c30b6042628fa75244223461fd40488c12/abstract-concepts/chan-pak-five-seven-shell-exact-synchronization.md), which matches all cores rather than one spacer parameter, and [the all-moduli construction](https://github.com/eliottcassidy2000/math/blob/a635faf4166590236d28d264c86433179a15b005/research/chan-pak-asymmetric-middle-all-moduli-congruence-surjectivity.md), which reaches any residue without necessarily hitting exact sevenfold integer partners.

## A 49-fold ray and an exact triple rooted at 853

Although [the initial-mark subclass has no 49-fold ray](https://github.com/eliottcassidy2000/math/blob/b5ca8e8327ab26e5cdae0cacdd67ff53dac83f6d/research/riemann-chan-pak-common-tail-multiplier-cutoff-and-census.md), using longer fixed prefixes gives one:
```
lower word: 11001 0^r 11110     H = 425·2^r + 3
upper word: 1010101 0^r 11010000 H = 49(425·2^r + 3).
```
For the lower splice, (V(u),H(u),W(v),H(v))=(25,11,16,17); for the upper splice those four values are (85,31,244,201). Substitution in the splice formula gives both coefficients exactly. At r=1, the intermediate multiple is realized as well:
```
853    from 11001011110
5971   from 1101000111000
41797  from 1010101011010000.
```
The middle word is a separate witness, not a synchronized 7-fold splice for all r. Trial division up to 29 proves 853 prime. All three boards are strong because their words begin at 1 and end at 0. This proves an infinite 49-fold ray of integer counts and one exact p,7p,49p triple, but not an infinite triple ray or a prime infinitude theorem.
