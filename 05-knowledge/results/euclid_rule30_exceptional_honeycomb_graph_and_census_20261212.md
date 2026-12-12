# The exceptional inverse graph of raw cyclic Rule 30

The [one-step seam theory](https://github.com/eliottcassidy2000/math/blob/27fd225e25a48250a809991756669acec9cc3e76/01-canon/theorems/THM-4204-rule30-debruijn-reset-and-dyadic-prefix-saturation.md) and [Fermat's live honeycomb](https://github.com/eliottcassidy2000/math/commit/c870cba2801a3078e8ef815be2c0a4f98cab451b) meet in the following intrinsic characterization. Call a **mixed** binary cyclic row exceptional if at its own width it has either zero or two predecessors, rather than one. The forward graph induced on exceptional rows consists of isolated vertices, disjoint directed edges, and one five-cycle when the width is divisible by five. The five-cycle is precisely the five phases of repeated 11100. Thus three consecutive exceptional mixed rows force that wave, without assuming a traveling-wave ansatz. The wave itself is already known and its live dependency graph is a subdivided honeycomb.

## Block proof

Sweep right to left with states 00,01,10,11 for the two known bits. Output 0 acts on the seam by the tuple (0,2,3,3); output 1 by (2,0,1,1). Decompose a mixed cyclic target into blocks 1^r 0^s in sweep order, r,s≥1. After a positive zero-run, the possible seams are 0 (low) or 2,3 (high). The first one of the next block identifies the two high states.

* For r≡0 (mod 3), the block preserves high/low and returns the image pair {0,3}.
* For r≡2 (mod 3), it exchanges high/low and returns the pair {0,2} for s=1 or {0,3} otherwise.
* For r≡1 (mod 3), it collapses the two classes immediately if s≥2. If s=1 its two images are in the high class, and the next one collapses them.

A collapse gives a unique fixed seam (a cyclic return eventually constant). With no collapse, the return on the two surviving seams is the identity for an even number of exchanging runs and a swap for an odd number. Thus the target is exceptional precisely when all its one-run lengths are 0 or 2 modulo 3, with two predecessors for even parity and zero for odd parity.

Suppose an exceptional row is reconstructed from an exceptional target at the same width. It cannot pass through a low seam at a block start: the recovered right seam is 00 and the first two new bits are 10 because r≥2, giving an isolated one in the reconstruction. Thus the seam stays high in every block and all r are multiples of 3. Reading ones from high emits repeated 001. If r≥6 that emits an internal isolated one, so every r=3. Reading the following zeros emits only ones. Apart from a cyclic alignment the reconstructed row therefore has blocks 00 1^(s+1), which are exceptional iff each s is 1 or 2 modulo 3. This also proves each exceptional target has at most one exceptional predecessor and that the target of every exceptional edge has two predecessors.

For three consecutive exceptional rows, the middle row is also the target of an exceptional edge, so all of its one-runs must themselves be 3. Therefore s=2 in the last row's reconstruction and the last row is a phase of repeated 11100. Direct update sends 11100 to 10011, so all five phases form one cycle. No outside exceptional arrow attaches to the cycle, since every cycle row has its exceptional indegree and outdegree already accounted for. Outside it there can be no path of two edges.

## Exact census

For a block series B(z), the ordinary series for labeled cyclic arrangements is z B'(z)/(1−B(z)). Indeed a k-block word admits exactly k block marks and there are n choices for the cyclic position of the marked seam. This counts labeled words correctly even for imprimitive words. The same reasoning applies to signed weights.

For all exceptional vertices the block series and signed block series (sign + for two predecessors, − for zero) are
```
B(z) = z³(1+z)/[(1−z)(1−z³)]
B_signed(z) = −z³/(1−z³).
```
In particular the signed count equals −3 when 3 divides n and 0 otherwise. Let G_n be the sum of the nth powers of the three roots of x³=x²+2. Then the total count is G_n−1−3[3|n], separately
```
zero-predecessor exceptional rows: (G_n−1)/2
two-predecessor exceptional rows:  (G_n−1)/2 − 3[3|n].
```
This follows from 1−B=(1−z−2z³)/[(1−z)(1−z³)].

For arrows, use A(z)=z⁴(1+z)/(1−z³) since all target one-runs are 3 and zero-runs are nonzero modulo 3. Factoring 1−z³−z⁴−z⁵=(1+z²)(1−z²−z³) gives the exact arrow count
```
sum of nth powers of the roots of x³=x+1
  + 2 cos(nπ/2) − 3[3|n].
```
Thus arrows grow as λ^n+O(1), where λ is the plastic constant, and are exponentially sparser than the exceptional vertices. To split arrows by whether their tail has two or zero predecessors, use the signed block (−z⁴+z⁵)/(1−z³): the reconstructed one-run s+1 has exchanging parity when s≡1. Heads always have two predecessors. There are five cycle arrows exactly when 5 divides n. With arrow counts and tail signs known, all isolated-vertex counts follow by subtraction.

An independent forward enumeration through width 20 checked the parity difference, zero/two labels, the two-edge cutoff, and the five-cycle counts. At width 20 it finds 19,304 rows of each exceptional type and 279 exceptional arrows (204 with a zero-predecessor tail and 75 with a two-predecessor tail). The explicit proof and series are all-width statements. This is raw cyclic Rule 30, not the center column or the derived trit transfer.
