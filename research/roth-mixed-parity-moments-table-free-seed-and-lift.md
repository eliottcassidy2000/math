# Mixed-parity moment decoding without a residue table

[The eight-slip decoder](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md) proves exact feasibility with a mod-32 seed table and a same-parity recursion. [Hadamard's low-bit simplification](https://github.com/eliottcassidy2000/math/blob/4abbf477aeffec63943adaf1dd99f32b95635f45/research/roth-eight-slip-mixed-moment-three-bit-decoder.md) replaces table *lookup* with congruences but still uses the table for lifting and seeds. This note constructs the seed and the lift, so the entire mixed branch and consequently the eight-slip recursion are now table-free. The argument is for the local slip model, not for the global Roth construction.

## Exact criterion for any n ≥ 6

For target moments (Z,W,U) in Z₂³ and a prescribed **mixed** number of odd entries 1≤h<n, the following are necessary and sufficient for n entries:
- W≡h modulo 4; U≡h modulo 2.
- Z−U≡2c modulo 4, where c has parity (W−h)/4.

In particular for n=8 allow any h=1,…,7. For W≡0 mod 4 only h=4 is possible and one obtains U−Z≡2−W/2 modulo 4. Otherwise there are two possible h values differing by four, allowing both parities of (Z−U)/2. Thus there are exactly 28 low classes modulo (4,8,4), hence 7,168 high refinements mod 32, all liftable.

## Construct a seed from counts, not from points

Let c be the number of 2's among the n−h even residues, and b the number of 3's among the h odd residues, using representatives 0,1,2,3. For their sums of first, second and third powers,
```
Z₀ ≡ h+2b+2c  (mod 4)
W₀ ≡ h+4c     (mod 8)
U₀ ≡ h+2b     (mod 4)
W₀−2U₀ ≡ −h+4(b+c)   (mod 16).
```
The first three rows fix the parities of b,c and imply necessity. For a lift with each coordinate in its chosen mod-4 class we also need W₀−2U₀≡W−2U mod 16. This amounts to choosing one of the two possibilities for b+c mod 4. We can do so *and* ensure that at least one shore uses both of its residue classes, as follows:
1. If both shores have size at least three, put the required count at an interior value in one shore, and toggle the other count by two (every required parity has two representatives in 0,…,s for s≥3).
2. If the smaller shore has size two and its count is odd, it already splits; toggle the larger count. If even, split the larger shore at an interior count of its required parity, and toggle 0/2 in the small shore.
3. If the smaller shore has size one, the larger has size at least five, so both parities have two interior counts differing by two.

This produces a seed with three distinct residues modulo 4 without enumerating n-tuples.

## Three-variable Hensel lift, valid from the very first bit

Vary only three seed entries aᵢ with distinct mod-4 classes by aᵢ→aᵢ+4 xᵢ, and hold the others fixed. Set ΔZ,ΔW,ΔU equal to the changes in the moments. The chosen seed makes the target differences integral in the following chart:
```
ΔZ/4,    ΔU/4,    ((ΔW/8)−(ΔU/4))/2 .
```
The three polynomials in x are respectively the sums of
```
x,
3a²x + 12a x² + 16x³,
(a−3a²)x/2 + (1−6a)x² − 8x³ .
```
Their formal Jacobian modulo 2 has rows 1, a mod 2, (a−3a²)/2 mod 2. The two same-parity representatives differ by two, so their entries in the last row differ by one; the third representative has opposite parity. Therefore the Jacobian is invertible at every x. On points of F₂ the value map is the *same* nonsingular linear map except that the last row has the first row added (because x²=x). Solve for x mod 2, then lift one bit at a time by the same invertible Jacobian. This matches any exact target in the chart. Unequal requests simply leave some target bits unspecified; pick any completion satisfying the low criterion, construct the seed and lift. When the mixed test fails, the original same-parity recurrence applies unchanged.

The numerical agreement checks reproduce all 32,768 mod-32 triples (7,168 pass), and verify the count-choice step for all 3,080 choices of n=6,…,40, h and the two count parities. The theorem and the lift do not rely on those checks.

## Archive route and limits

The [marked coset-jet reduction](https://github.com/eliottcassidy2000/math/blob/6bfe83477462fef5c37c3ca45e4e9737983b878c/research/ramanujan_roth_coset_jet_mixed_precision_exact_reduction_20261215.md) preserves named precision at each site; here the joint change-of-coordinates has a derived bit of W−2U that must be chosen *before* the lift, even when only Z and U were used for the coarse test. The [bounded-repair atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/a5284fefe28e30dec5a7b13526aaf9e656938c77/abstract-concepts/bandlimited-dual-versus-localized-unit-repair.md), [moment translation](https://github.com/eliottcassidy2000/translations/commit/7c1f5823f7ab53ab29fb1b61ff52ddf202572d54), [arbitrary-depth parity decoder docket](https://github.com/eliottcassidy2000/each-problem/commit/89676b8969062250febc3752b9c734d90b420f0b), and [mixed-precision number index](https://github.com/eliottcassidy2000/numerology/commit/90dcde591fc43a3c6650d3b2891e1663ea47b752) separate the local read budget from any inference about higher arithmetic. This treats three moments, not higher-moment lifting or actual prime-gap realizability.
