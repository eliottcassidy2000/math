# The sharp number and cap of curried Gilbreath append bands

Let D be adjacent absolute difference on a finite row of nonnegative integers. Fix a prefix x of k symbols. Append one symbol z, and call z safe if the resulting depth-k apex is at most an integer tolerance T≥0. This is the normalized prime-gap threshold T=1 in the [four-zero tile and boundary reduction](https://github.com/eliottcassidy2000/math/commit/fc9d398fc3355d1f7844c5ad36219fa55f32d602). A band is a maximal interval of consecutive safe integers. All bounds below are for arbitrary integer cones, not for consecutive prime gaps.

**Theorem.** There are at most 2^(k−1) safe bands. For k≥3, the least common cap B on the prefix and the appended variable at which all these bands can occur is
```
B=(T+1) 2^k − 4T − 2.
```
For k=2 the sharp cap is T+2, and for k=1 it is zero. In particular, tolerance 1 at k=4 gives eight bands at the sharp cap 26.

## Exact backward rule

Read the right flank a_i=(D^(i−1)x)_(k−i), i=1,…,k, with zero-based index on that row. With f_a(u)=|u−a|, the apex on append z is f_(a_k)∘…∘f_(a_1)(z). Starting with [0,T], pull each band [l,u] back under the next fold f_a by taking
```
([a−u,a−l] ∪ [a+l,a+u]) ∩ [0,∞).
```
Coalesce adjacent integer intervals. In the final variable also intersect [0,B]. This is exact and works with a residue filter on z as well (intersect the output intervals with the allowed residue classes). The first pullback is one band; each subsequent one at most doubles, and clipping the final interval cannot increase their number.

To attain equality, at every doubling the incoming set must exclude 0 (otherwise its first band's two copies meet). The largest incoming band's lower endpoint must be ≤a, or its left copy is lost. For any doubling other than the last, the outgoing set must also exclude 0, or the next doubling is impossible. These last two requirements force a strictly above the *upper* endpoint of the largest incoming band: if a were within that band the new set would include 0. Conversely these conditions yield disjoint integer bands, since the two sides of the fold are separated by the missing integer a and each side preserves the old gaps.

The upper endpoint of the largest incoming band before using f_(a_i) is T+sum_(j>i) a_j. For i≥2, excluding 0 after applying this fold therefore requires
```
a_i ≥ T+1+sum_(j>i) a_j.
```
This includes i=k, when the single initial pullback must exclude 0. No rightmost band has been clipped at the intermediate stages, so the lower endpoint of the rightmost band entering the final fold is sum_(j≥2) a_j−T. Write S=sum_(j≥2) a_j. The last fold must have a_1≥S−T, and the cap must reach at least a_1+S−T to meet the rightmost band after the last fold. The preceding recursion gives S≥(T+1)(2^(k−1)−1), proving the lower bound for k≥3.

## Realizing the fold sequence, including the missing endpoint

Equality chooses a_i=(T+1)2^(k−i) for i≥2 and a_1=S−T. These are the right differences of the geometric row x_j=(T+1)2^j−(2T+1), j=0,…,k−1, except x_0=−T. Its neighbor is 1. Reflect only x_0 about 1, to T+2: the full first difference is unchanged, all symbols are nonnegative, and the last symbol is unchanged. Thus the prefix and the appended safe bands fit into B for k≥3. At k=2 the prefix (T+2,1) works at cap T+2. Below this cap, a_2>T forces B=T+1 and the prefix to consist of 0,T+1 in one order. If a_1=0 there is no doubling, and if a_1=T+1 the rightmost band begins outside the cap. At k=1 take x_0=0.

For instance, at threshold 1 the width-four prefix is (3,1,5,13), with right flank (13,8,4,2) and cap 26. Its clipped safe bands are {0}, [2,4], [6,8], [10,12], [14,16], [18,20], [22,24], {26}. The two singleton ends are why rounding the cap up to a power of two misses the optimum.

**Connection to the two staircase directions.** A forward certificate traces feasible source height to the marked apex. The backward fold rule instead computes the exact remaining heights allowed on an unfilled right edge. They can be intersected at the same mark without retaining the entire triangle. The cap theorem quantifies the worst possible cost of storing that backward set as intervals. It neither forces this worst-case flank on primes nor proves the anchored Gilbreath claim.
