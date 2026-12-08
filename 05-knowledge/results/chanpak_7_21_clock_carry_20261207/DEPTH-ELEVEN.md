# Four cores give eleven complete ternary levels above 23 with a five-bit left flank

**FINITE-EXACT.** This is a scalar construction with different boards allowed at every height, following [the first exact re-seeded return](INVERSE-AND-RESEED.md). It does not prove Chan–Pak or provide an all-depth induction.

The four ordinary cores (outgoing masks, vertex zero is the low bit) are
\[
P=(0,1,11,19,7,31,63),\quad C=(0,1,11,19,71,31,47),\quad
L=(0,1,3,23,71,31,47),\quad U=(0,1,11,19,103,15,47).
\]
Use all 128 apex masks on the core and place it between transitive flanks. The left flank reads the binary address \(x\) as direct apex out-tags; the right reads the reverse complement of the binary address \(y\). Address zero means the empty flank. Between ordinary blocks, all arcs go left to right.

## One flank: the independently replayed baseline

With \(x=0\) the 512 core/mask choices give 422 distinct exact profiles. They represent 3,240,692 of the 3,250,000 positive odd heights below 6,500,000. The longest contiguous run of odd heights in this scan has 3296 values, from 39,885 to 46,475. The bank still misses 47, 2893 and 7491.

From 8357 the restricted bank gives every descendant through depth four and misses one of 243 at depth five and five of 729 at depth six. Repeated upper children admit six complete forks; the last is 6,092,977 / 6,092,979 / 6,092,981. From 23 the same bank gives every descendant through depth five and an eleven-step chain of complete forks obtained by following the lower child. The final fork has parent 1,299,079 and children 3,897,235 / 3,897,237 / 3,897,239. **A single long fork path is weaker than a complete tree.**

## Five bits on the left remove the missing branches from 23

Now permit \(0\le x\le17\), keeping the same four cores. In the half-index \(k=(h-1)/2\), children append one digit 0, 1 or 2. Consequently depth \(j\) below 23 is exactly the odd interval from \(22\cdot3^j+1\) to \(24\cdot3^j-1\). The scan gives:

| Depth | First left-address cap that fills the whole level | One-sided misses |
|---:|---:|---:|
| 6 | 2 | 2 |
| 7 | 11 | 7 |
| 8 | 4 | 17 |
| 9 | 6 | 60 |
| 10 | 15 | 165 |
| 11 | 17 | 561 |

Both depth-six holes are short explicit readings: \(16,149=L/34/(1,47)\) and \(17,341=L/106/(2,24)\) (core / mask / (left, right)). At depth eleven the **only** hole at cap 16 is \(4,188,085\). It is filled by \(U/55/(17,709)\). Holding this core, mask and left address fixed, the right profile is \(527+9f(y)+5903y+9(y\bmod2)\). Independent subset DP at \(y=0,1,2,3,4,5\) gives \(527,6439,12351,18245,24175,30069\). At \(y=709,\ f(y)=258\), giving the stated height. Mask 55 is the same numerical mask as the earlier re-seeded lower child, albeit on a different ordinary core.

Altogether there are **265,720 distinct represented heights** in the full tree of depths 0 through 11 above 23, including 177,147 at depth eleven. This is not a global coverage claim up to the largest height.

## Replay specification

Use \(f(0)=0,\ f(2v+1)=f(v),\ f(2v)=f(v)+v+(v\bmod2)\). The inherited [two-flank formula](../chanpak_ternary_buckets_20261122/DIRECT-FORK.md#four-seven-vertex-readings) is
\[
h(f(x)+f(y))+qxy+tx+cy+r(x\bmod2)+e(y\bmod2)+k.
\]
Let \(A_{ij}\) denote the literal count at addresses \(i,j\), and h the ordinary path count of the core. Use endpoint subset DP to obtain
\[
k=A_{00},\quad c=(A_{02}-k-2h)/2,\quad t=(A_{20}-k-2h)/2,\quad
q=A_{11}-A_{01}-A_{10}+k,\quad r=A_{10}-k-t,\quad e=A_{01}-k-c .
\]
For fixed x set \(a=h f(x)+tx+r(x\bmod2)+k\), \(\ell=c+qx\), \(d=e\). If \(\ell>0\) enumerate \(y\) through \(\lfloor(C-a+\max(0,-d))/\ell\rfloor\) for the numerical scan cap C, since \(f(y)\ge0\). If \(\ell=0\), all such profiles here have \(d=0\); strip trailing 1s and test only even y through \(\lfloor2(C-a)/h\rfloor\), since \(f(2v)\ge v\). Mark exact odd heights, deduplicating the four-coefficient profiles \((a,h,\ell,d)\) when convenient. The independent one-sided and cumulative two-sided scans described above use this bound. For a depth tree indexed by \((h-1)/2\), its depth at a covered node is zero if any child is missing and otherwise one plus the minimum child depth; use maximum instead of minimum for the single-chain property. The cap limits the reported scope.
