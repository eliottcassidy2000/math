# An all-length alternating terminal veto for Gilbreath lanes

Extend [Euclid's terminal 101 diamond](https://github.com/eliottcassidy2000/math/blob/f356270eefb5c533c361bd86cbf6025cc301fab3/research/euclid-gilbreath-terminal-diamond-height-veto.md). Keep the same certified binary gate lane: gate bits propagate by neighboring XOR, and two height parents a,b at gate c produce F_c(a,b)=||a−c|−|b−c||. The height cap M≥3 never grows. No restriction to a single spike or binary height background is used.

**Theorem.** If any terminal gate row of odd length L≥3 is 10101…01 (both ends one), the apex is at most M−2. This is sharp for each isolated ladder and each M≥3. For L≥5 the last three gate rows are all zero, so the old three-row test does not detect the veto. A predecessor can still pay just one nonzero gate: start from a zero of the alternating row, take an appropriate child in the next all-one row, and continue through zeros.

After the alternating gate row the resulting height row x has length L with x_i≤M−1 at every even index: a gate 1 maps parents in [0,M] into [0,M−1]. The next gates are all 1, then all zero. Put u_i=|x_i−1|. The rest of the height calculation is the ordinary absolute-difference triangle on u, including its very first row of differences. At every even index u_i≤M−2. Two ordinary steps on three consecutive values give
```
||u_i−u_(i+1)|−|u_(i+1)−u_(i+2)|| ≤ |u_i−u_(i+2)|.
```
Thus the bound M−2 is propagated on the entire even-indexed rail every two steps. There are L−1 steps, an even number, so the apex lies on that rail. This is a shared-height inequality, not a path-charge estimate.

For sharpness start the given L-gate row with height parents x₀=M, x₁=1, x₂=2, x₃=1, x₄=2, and so on to length L+1. The first height row becomes (M−1,1,…,1), the transformed inputs for the all-one row are (M−2,0,…,0), and the endpoint value M−2 persists through the final zero gates.

## Finite prime-array replay

Use the [published two-million-prime scan](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/research/euclid-gilbreath-actual-prime-two-million-gate-filter.md), with the same six initial depths, parity eligibility and path test. Among old path-test passes, the alternating ladders reject:

| double depth | old 3-gate diamond | extra from longer ladders | longer lengths and counts |
|---:|---:|---:|---|
| 6 | 76 | 176 | 5:176 |
| 10 | 2 | 43 | 5:8, 7:21, 9:14 |
| 16 | 0 | 1 | 13:1 |

No hot apex is rejected. Windows may overlap. This is exact finite prime-array evidence, not a leading-wall or independence statement. To reproduce, set veto=0 immediately before the existing n-loop and insert before its i-loop:
```js
if(n>=3 && (n&1) && g.slice(0,n).every((bit,i)=>bit===(1^(i&1)))) veto=n;
```
After computing hot and pass in the existing scan, count veto by double depth only when pass is true, and check hot is false for each counted window. Two distinct nonzero ladder lengths cannot occur in the same cone: below an alternating row there is one all-one row, then only zeros.
