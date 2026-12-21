# A joint shift and dilation beats either repair alone

[Erdős’s one-short-gap shift classification](https://github.com/eliottcassidy2000/math/blob/d3fb044f8ac69bb3d8dabbe96eac5e350021b8d6/research/erdos-gilbreath-one-short-gap-exact-affine-shift-classes.md) gives span 1208 by a pure shift and 1630 by a pure dilation, retaining both original wheel rules, for the 7-gap alphabet {2,28,54}. If both operations are permitted simultaneously, the exact minimum is **946**, attained by **2g+42**, giving {46,98,150}. This is an admissible pattern with a scaled difference triangle, not a consecutive-prime occurrence or a repair retaining the original raw heights.

## General homogeneous CRT reduction

Let L be the gap count, B the original long gap, Δ the difference between the long and short gaps, and pick a most balanced permitted short position (as in the cited two-arc theorem). Apply g↦ag+b with integer a≥1, b≥0, and require z=aB+b to be even. Repaired span is
```
Lz−aΔ = (LB−Δ)a+Lb.
```
For each odd prime p≤L+1, substitute Δ'=aΔ into the local wheel test. If a≡0 mod p, then Δ'=0, so z must be zero: otherwise L+1 consecutive multiples of a nonzero step fill the wheel. If a≠0 mod p, the local tests only depend on c=z/a mod p, as multiplying all offsets by a unit preserves residue occupancy. Hence the entire allowed set is a union of lines
```
z ≡ c a (mod p),   c in the original shift-slope list.
```
This includes the origin, and there is no omitted vertical line. At p=L+1 with unscaled Δ nonzero mod p, all slopes c are allowed, including the repeated-offset slope c=Δ. At forced primes the line is just z=0. Any original wheel rule that is homogeneous, such as a vanishing long step modulo q or opposite short and long steps modulo r, adds a linear congruence and can be intersected with this list.

CRT glues the allowed slopes into finitely many modular lattices z≡ca mod M, including z≡0 mod 2. In one lattice, at each a take the least nonnegative b congruent to (c−B)a modulo M. Then compare the exact linear costs above. Starting from any feasible cost U, it suffices to check a≤U/(LB−Δ), so neither an unbounded two-parameter search nor a fresh short-position search is required. Balanced placement is still best in the sense that every feasible pair (a,z) for any other permitted position also works there.

## Seven-gap calculation

Here L=7, Δ=52, B=54, and the hot short positions 2 and 4 have longest arc width 5. Evenness and the forced 3- and 5-wheels give z=30k. Keeping the opposite-step rule mod 7 gives 2z≡52a, equivalently k≡−a mod 7. These are the only restrictions through L+1. The original span is 326, so a≥3 already costs at least 978, independently of b. For a=1, k≥2 and k≡6 mod 7, so k=6, z=180 and span 1208. For a=2, k≥4 and k≡5 mod 7, so k=5, z=150 and span 946. The two balanced hot positions both attain it. The 3-wheel sees a long step 0 and a short step nonzero; the 5-wheel likewise; the 7-wheel sees long step 3 and short step 4. Primes above 8 cannot be filled by eight protected positions.

The exact modular-lattice step connects [rooted CRT](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md), [the ternary carry price](https://github.com/eliottcassidy2000/math/blob/1518d006df004ea002a0458b3633ba3694f14eda/research/shannon-ternary-repunit-exact-detection-and-presentation-gap.md) where two separately optimized coordinates need not minimize a combined cost, and [the guarded long-prime matching](https://github.com/eliottcassidy2000/math/blob/d404c6493046a9eea3a86766a8e4e663e38fa048/research/shannon-gilbreath-sharp-witness-rainbow-guard-pairs.md) where a slope choice and the subsequent adjacency guards are distinct optimization stages.
