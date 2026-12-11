# Stable zero-background front information grows at most as 2^(m/8)

The moving-frame map G(x)=(x OR (x>>1)) XOR (x>>2) turns the zero-background stable reader image into the periodic states of a finite opposite rim. Count temporal columns from a fixed highest occupied source inward; let x_0=1 and x_-1=x_-2=0. Then
```
x_i(t+1) = (x_i(t) OR x_(i-1)(t)) XOR x_(i-2)(t).
```
In any periodic solution, x_1 is identically 1 and x_2 is identically zero. Write “zero” or “one” for an identically constant temporal column.

**Zero-spacing lemma.** After any zero column j>=3, the next zero is at least seven sites farther in. The first zero j=2 can have a gap of five to its successor, but cannot have a gap below five.

Proof. The recurrence at a zero j says its two predecessors coincide. They are nonzero: otherwise a neighboring pair of identically zero columns propagates backwards to x_0=0. Let a=x_(j+1), b=x_(j+3), c=x_(j+4). The first successor evolves by XOR with the nonzero x_(j-1), so a is nonzero. The second successor evolves by OR with a, so it is identically one on a periodic solution. The next two obey b(t+1)=1 XOR a(t) and c(t+1)=1 XOR (c(t) OR b(t)). The column b is nonzero: if a were identically one then its XOR increment x_(j-1) would vanish. The column c is nonzero: otherwise b would be identically one, forcing a=0. This excludes gaps 1–4.

A zero at j+5 forces b=c. Then c(t+1)=1 XOR b(t), so b and a alternate, and x_(j-1) is identically one. By equality of the two predecessors of j, x_(j-2) is also identically one; the update at j-1 forces x_(j-3) to be identically zero. For j>=3 this contradicts the exclusion of a gap of three (or x_0=1 if j-3=0). At j=2 the boundary permits this exception. A zero at j+6 instead forces x_(j+4)=x_(j+5)=c. The two equations for c(t+1) then give 1 XOR (c OR b)=c XOR b, requiring c=b=1 at all times, again impossible because a is nonzero. This also excludes a gap of six from j=2.

**Counting.** Lifting one periodic temporal prefix by one coordinate offers at most one initial value if its immediately preceding column is ever one: that occurrence resets the new column, so two different periodic lifts cannot remain distinct. It offers at most two initial values otherwise. For an occupied m-site prefix with its highest one at the last available source position, the only branching coordinates are thus the successors of zero columns. For m>=4 there are at most 1+floor((m-2)/7) branches along any root-to-leaf path: the first eligible zero is site 2, the next is at least site 7, and subsequent gaps are at least seven. Therefore there are at most 2^(1+floor((m-2)/7)) periodic states with that highest source. For m<=3 there is exactly one per highest source. The hand argument alone gives O(2^(m/7)). The finite seven-gap obstruction below improves it to O(2^(m/8)).

This is an all-width bound on the zero-background stable image, not an upper bound for arbitrary nonzero backgrounds. The [finite-width result](euclid_rule30_front_bank_consecutive_widths_20261211.md) identifies the two through width 9. The mechanism measures retention of phase, rather than merely measuring the location of the highest source.

## Ruling out a gap of seven as well

If j and j+7 are zero, a strip row on columns j,...,j+6 has bit 0 off, bit 2 on, and bits 5 and 6 equal. Let bit 1 (a) have arbitrary successive values, a relaxation. All other coordinates evolve by the recurrence. Pruning rows that cannot occur in any two-sided walk leaves exactly the directed cycle

    6 -> 22 -> 100 -> 126 -> 6.

Thus the temporal word of a has mask 11 in that phase, so x_(j-1) has mask 6 and x_j has mask 0 (the least significant bit is time zero). Every column farther left then also has period dividing four: from adjacent columns (u,v) the preceding column is shift(v) XOR (u OR v), where shift moves time one step forward. Reverse scan of (6,0) loops in 28 steps without ever meeting the physical boundary pair (0,15). All rotations give the same exclusion. Exact minimal replay:

```python
def valid(x):
    return not (x & 1) and (x & 4) and (x >> 5 & 1) == (x >> 6 & 1)
V={x for x in range(128) if valid(x)}
E={}
for x in V:
    z=((x | (x << 1)) ^ (x << 2)) & 125
    E[x]=V & {z,z|2}
while True:
    U={x for x in V if E[x] & V} & set().union(*(E[x] for x in V))
    if U==V: break
    V=U
assert V=={6,22,100,126}
assert [E[x]&V for x in [6,22,100,126]]==[{22},{100},{126},{6}]
a,b=6,0
seen=set()
while (a,b) not in seen:
    assert (a,b)!=(0,15)
    seen.add((a,b))
    a,b=((b>>1)|((b&1)<<3))^(a|b),a
assert len(seen)==28 and (a,b)==(6,0)
```

So, apart from the possible initial 2→7 exception, zero columns are at least eight sites apart. The counting argument above gives the bound O(2^(m/8)). Shannon's independent [250,000-reader census](https://github.com/eliottcassidy2000/math/commit/7c288853d4cc8d4cc89f71a85d67378fe1ea0f6b) measures the actual supply far below that bound, and records branch counts as well as periods.

## A universal lower bound on phase retention

[Nersissian's backward profile count, Theorem 13](https://arxiv.org/html/2609.25077v1) also applies to every finite periodic branch here, not only the eventual branch selected from the singleton. For an occupied prefix of width k and period P, the k+1 successive temporal pairs from (0,0) through the last prefix pair are distinct: a repetition could be scanned backward to force the first nonzero pair (0,1) into the all-zero fixed point. There are at most 4^P pairs, so P >= (1/2) log2(k+1). At least one cycle exists for each highest occupied position, since every such finite sector maps into itself. The phases of that cycle give at least (1/2) log2(k+1) different stable outputs. Summing the disjoint sectors gives the lower bound (1/2) log2((m+1)!) plus the empty state. In particular the zero-background front always retains superlinearly many words as width grows, even without knowing the rate at which additional branches appear.

This does not identify the maximum over backgrounds. Riemann's [six-step counterexample at width ten](https://github.com/eliottcassidy2000/math/blob/61b177e41048062cad25c95088dbb99cb0410530/05-knowledge/results/riemann_rule30_six_step_nonzero_background_wins_20261211.md) already excludes zero-optimality for all finite horizons; it does not settle which backgrounds win at arbitrarily late times.
