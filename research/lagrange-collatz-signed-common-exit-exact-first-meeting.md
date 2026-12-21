# Where the signed 110 rails first meet

The [Principia public Collatz notebook](https://www.principia-math.com/watch/collatz) distinguishes unbounded orbits and nontrivial cycles, and its reverse-tree corrections are a reminder to keep the boundary event named. Here the local distinction is between a common first drop below the starting heights and the first shared integer. Start from [the ternary common-exit criterion](https://github.com/eliottcassidy2000/math/blob/c84980d27182112ed1f34f89e243e07a498d35a0/research/collatz-signed-cooling-common-exit-ternary-gluing.md) and the archive's [late-join and first-drop separation](https://github.com/eliottcassidy2000/math/blob/f62c9092735d6d1943cbe561aba5ff2c501b159b/research/collatz-late-joins-double-exit-and-table-seam.md).

On the plus and minus rails write the shortcut map as even x↦x/2 and odd x↦(3x+s)/2, with s=+1 or −1. Assume at least one 110 block on each rail, with depths k,ℓ, and exact cooling counts a,b to the same positive odd exit z. Put K=max(k,ℓ). If
```
z > 20·9^K,
```
then the entire common set of visited integers up through this exit is exactly the shared even suffix and its odd endpoint:
```
{2^(min(a,b)+1) z, 2^min(a,b) z, …, 2z, z}.
```
In particular the first common value is 2^(min(a,b)+1)z, **one step before the shorter cooling run even begins**. This conclusion can be combined with the common-exit constructions where both paths first fall below their own starts at z.

## Proof: the intercept remembers the sign

On a rail with sign s and cooling a, pull back j≥1 whole blocks from its spill 2^a z. The next three visited values (start of that block, then the two odd-step images) are affine in z with intercepts, respectively,
```
5s((8/9)^j−1),
s((15/2)(8/9)^j−7),
s((45/4)(8/9)^j−10).
```
The first two intercepts have sign −s for every j≥1. The third has sign −s for j≥2, and is zero for j=1. That exceptional last value is twice the spill because the next step is the final even step of 110. All subsequent cooling values also have zero intercept.

Before these zero-intercept suffixes every plus intercept is strictly negative and every minus intercept strictly positive. Hence affine expressions from opposite rails can agree identically only when both intercepts are zero, which gives exactly the common powers of two displayed above. If the slopes differ, their difference has magnitude at least 9^(−K): at block start the slope is 2^a(8/9)^j and the slopes after odd steps multiply by 3/2, with 8^j absorbing the denominators. Cooling slopes are integers. Finally both intercept magnitudes are at most 10. A nonidentical pair therefore cannot agree for z>20·9^K. This also supplies a finite exact exceptional list below the bound by solving the affine equalities and intersecting with the permitted ternary progression.

The hidden-pair analogy is narrow but useful: equality of a projected readout (here a shared exit) does not identify the first labeled encounter. The signed affine intercept distinguishes the earlier roles, and the denominator bound makes the distinction uniform across all pairs of times for a fixed word. This is an exact join result for a restricted word family, not a certificate of universal Collatz descent.
