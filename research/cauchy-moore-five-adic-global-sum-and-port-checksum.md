# The deep Moore gluing channel is the global sum; the port readings supply only the five-digit seam

This extends [Parmenides's named radial 125-channel](https://github.com/eliottcassidy2000/abstract-structures/blob/c76d965b7a106b3191bcaa7a1a3d9b65d1000511/concepts/marked-path-jet-comparison/moore-radial-five-adic-three-level-gluing.md) and [Erdős's shared constant shadow](https://github.com/eliottcassidy2000/math/blob/1a478e444f1c34eb2f309b5f98c74f298afca9f6/research/erdos-moore-mod-prime-square-lift-is-terminal.md). All Moore-57 statements are conditional on existence. There is no remaining deep rank to infer from different roots: every named root's deep read is the same global checksum plus a one-digit local correction. This does not decide the characteristic-three weight-76 lift or construct a weight-90 characteristic-five word.

## A simultaneous reader without choosing a root

Let L=Z₅^3250, B=A+8I, s(x)=Σx, and let D be the sum of the three saturated integral eigenspace lattices. The full quotient is identified by
```
 x ↦ (s(x) mod 125, Bx mod 5).
```
Its exact image consists of all pairs (s,y) with y∈im(B mod 5) and B y=(s mod 5)·1. Indeed B²=15B+J gives that condition, and for any lift of y it fixes the sum modulo five. Adding 5 times a coordinate unit adjusts the sum by any desired multiple of five modulo 125 while preserving y.

The kernel is exactly D. All three eigenlattices are killed by the two reads. Conversely, if the reads vanish then s(x)/3250∈Z₅ because v₅(3250)=3. Subtract that scalar multiple of 1 to center x; this does not change Bx mod five. For a centered vector w the rational projector onto the +7 leg is B/15, so B w divisible by five makes that leg integral and its complementary −8 leg integral too. This proves the identification directly, without any choice of radial basis. In particular the centered quotient has dimension rank(B mod 5)−1 over F₅, and the total quotient is cyclic of order 125 plus rank(B mod 5)−1 channels of order five. A section of the global sum map can use any unit vector, but the section depends on that choice.

## Which root changes which part?

At a root u write x₀,x₁,x₂ for shell averages. Since 3192=56·57, direct substitution gives both identities over Z₅:
```
3192(x₀+7x₁−8x₂) = 400(Bx)_u − 8s(x);
3192(x₁−x₂)      = 57(Bx)_u − 455x_u − s(x).
```
Therefore the second read modulo five is 2(Bx)_u−s(x) after multiplication by 3192. The first read modulo 125 is a global sum, corrected by 25 times a local B-digit. The cancelling multiplier is 75. Explicitly the root-independent version is
```
3192[(x₀+7x₁−8x₂)−75(x₁−x₂)] ≡ 67s(x) (mod 125).
```
Indeed 400−75·57=−3875 and 75·455 are divisible by 125. Thus a single root's two reads isolate the deep checksum exactly, and all roots' shallow readings recover the remaining y bank. On centered input every deep radial reading already lies in 25Z₅, and its last digit is the same named local mark that appeared in the shallow read, up to a unit.

The same proof applies to Hoffman–Singleton with B=A+3I, B²=5B+J, and 50 vertices: use sum modulo 25 and B mod five with the same image constraint. This gives a direct explanation of the different deep channel despite the same three-step radial Jordan picture.

For an exact connection to the earlier archive: the [Smith-budget half-address card](https://github.com/eliottcassidy2000/abstract-structures/blob/535467695c256eada77f3c829d6dceaf88679287/concepts/information/half-address-parity-legs-and-mixed-arity-smith-budget.md) distinguishes a retained marked coordinate from a saturated carrier; the [K₄ parity clutch](https://github.com/eliottcassidy2000/math/blob/c2d36cf6f155c0d6910fce19dc70e0803f2a6984/01-canon/theorems/THM-2756-opposite-edge-projectors-parity-cancellation-and-integral-clutch.md) has several shallow channels rather than one deep one; the [five-coordinate Pythagorean fold](https://github.com/eliottcassidy2000/math/blob/72fd0aef93b351202a6342d96ed085e6c2e761d8/research/cauchy-halves-evens-odds-dyadic-pythagorean-folds.md) similarly makes the depth cost a named residue instead of an inference from the Euclidean norm. The present checksum is an integral lattice identity, not a probabilistic model.
