# The exact least distance period of the local Gilbreath charge table

Use [Gauss's low-bit rule](./gauss-gilbreath-local-charge-low-bit-catalog.md). For window syndrome length s≥2, put P=2^ceil(log₂ s). The **least period** of the whole charge table j↦(C(j;z))_z is:
```
P      if s=P/2+1,
2P     if s≥P/2+2.
```
For s=1 it is one. Thus the extra high bit is unnecessary at the first window length in every new dyadic scale, and necessary at every larger length in that scale.

The minimum weight is determined by the set of nonzero columns in the Pascal window. Conversely that set is exactly the set of syndromes of weight-one cost, so least periods agree.

## Why the high bit is invisible at s=P/2+1

The only potentially new length-s windows at shift P are across the seam between two occupied P-blocks, where both blocks carry the motif of j mod P. If the largest bit of that motif is zero, its last occupied offset is at most P/2−1. The distance to the next block's first occupied offset is therefore at least P/2+1, and a window of s=P/2+1 cannot see both. If the largest bit is one, the motif is two identical copies of the smaller motif with period P/2. Any window of length P/2+1 straddling an occupied block seam already occurs across the internal seam of those two copies: the P/2 available internal starting positions already constitute one complete set of phases for a window of length P/2+1. Occupied-to-empty and empty-to-occupied boundaries already occur at the outer ends regardless of j's next bit. Thus adding P does not change the column set.

## Sharpness

A periodic sequence with period a power of two has least period dividing that power. At s=P/2+1, compare j=0 and j=P/2. The former gives only unit columns, whereas the latter gives the two-endpoint column with ones at positions 0 and P/2. So P/2 is not a period, proving the period P. This argument includes s=2.

At s≥P/2+2, compare j=P/2−1 and j=P/2−1+P. The first motif is a run of P/2 consecutive ones. The second has two such runs, with a gap of P/2 zeros. A window with one endpoint on each side of that gap shows a column with a zero between two ones, impossible in any window of the first single run. In fact a window of minimum length P/2+2 across the seam has only its two endpoint ones; for larger s, it suffices to extend such a window within the allowed zero-padded support. Hence P is not a period and the period 2P is sharp.

This result is about the complete local minimum-charge lookup, not the optimal number of information reads on any particular old prime tape.
