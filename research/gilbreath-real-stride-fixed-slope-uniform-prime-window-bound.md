# Fixed real slopes give bounded prime windows, not just polylogarithmic ones

The [finite-offset real-stride estimate](https://github.com/eliottcassidy2000/math/blob/a78fabfdaa0dea06c0b41a72edc7d258a9dc3591/research/gilbreath-prime-hot-runs-real-slope-phase-and-carry-bound.md) and its [wheel compression](https://github.com/eliottcassidy2000/math/blob/7d7937d3ccb196eb0376b48067e62b7ac3d5be50/research/gilbreath-real-stride-wheel-compressed-offset-palettes.md) allow slopes that grow with the prime range. If the slope stays in a fixed compact positive interval, a direct rotation/CRT argument removes the dependence on the prime range **entirely**. This includes irrational slopes and arbitrarily changing offsets.

**Theorem.** Fix a finite nonempty E⊂Z and 0<a≤A<∞. There exist finite M,P, depending only on E,a,A, such that no M consecutive integers j can have all
```
floor(β+jα)+e_j,     e_j∈E,
```
prime and greater than P when α∈[a,A]. The bound is independent of β and of the choices or order of the offsets. In particular every fixed positive irrational or rational α has a constant cap once the checkpoints exceed a fixed finite threshold.

## A local wheel whose obstruction survives slope perturbation

Fix a reference α₀>0. Give each pair (e,i) with e∈E and i∈{0,1} its own distinct prime q_(e,i). If α₀=u/v is rational in lowest terms, choose these primes not dividing u; in the irrational case any distinct primes work. Let W be their product. Use CRT to find an integer T with
```
T + i + e ≡ 0 mod q_(e,i)    for all (e,i).
```
Consequently every offset is blocked both when the nominal floor is T mod W and when it is T+1 mod W. The two consecutive floor cells give a single **open** interval J=(T/W,(T+2)/W) on R/Z, interpreting wraparound cyclically. Every point in J has nominal floor one of those two residues. The shared interior boundary is harmless, since both cells are killed.

At the reference slope, the rotation x↦x+α₀/W on R/Z hits J from **every** starting phase in a finite uniform number of steps. If irrational, density of an irrational rotation means the translates J−jα₀/W for j≥0 cover the compact circle; a finite subcover gives M₀. If rational, the denominator of u/(vW) is vW (because gcd(u,vW)=1); the full rotation orbit is a grid of mesh 1/(vW)≤1/W, strictly less than the open interval length 2/W. It therefore hits from every starting phase, with M₀≤vW.

The finite hitting guarantee remains true in a neighborhood of α₀, with the *same* wheel and M₀. One way to see this: take the maximum, over the first M₀ iterates, of the distance to the complement of J (zero outside J). The resulting continuous function of starting phase and slope has a strictly positive minimum at α₀ over the compact phase circle. This avoids any assumed constancy of the floor carry. Using two consecutive killed cells rather than one guarantees a strictly positive margin even when the reference rational has denominator one.

## Uniform constants and scope

Cover [a,A] by finitely many of those open slope neighborhoods. Take M to be the largest associated hitting time and P to be the largest prime used in their wheels. After absorbing the start index into β, every proposed M-term block has a checkpoint divisible by a prescribed prime ≤P, no matter which offset is chosen there. A prime larger than P cannot meet that conclusion. For an irrational α₀ the local construction is effective from a sufficiently fine finite rotation net; for a rational one it uses the explicit vW bound. The compactness step itself does not supply a good dependence on A as A grows.

For Gilbreath this applies when the marked period boundaries obey such a real-stride model with a fixed offset list and uniformly bounded average stride (for example a fixed bounded-gap regime and a bounded slope hypothesis). It neither derives cumulative error control from the hot colors nor proves the leading wall. It separates the unbounded-slope cost from the Beatty carry: irrationality alone is not a reason for a growing logarithmic upper bound.
