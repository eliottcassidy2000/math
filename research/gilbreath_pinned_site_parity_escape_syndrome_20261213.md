# Three parity changes are needed to get around the pinned Gilbreath mark

[Euler's joint trajectory count](https://github.com/eliottcassidy2000/abstract-structures/commit/c0ebf503dcafa68a2fd02e90bf1bdda2f78d4099)
finds site 9 in every low-cost violating word at the earlier
cut of the named prime cone. Under fixed parity it is actually
in **every** Lucas window, so pinning its literal height to 1
kills all hot completions, irrespective of their cost.
What if the parity tape itself is allowed to change?

For the 45-site cut (44 updates to the apex), keep site 9
at literal value 1 and release every other magnitude
to {0,1,2,3}. Count only deviations from the original
top parity word. Exactly **three** such deviations are
necessary and sufficient for a hot apex. This permits
many non-parity magnitude changes and so is stronger as
an exclusion test than a restriction to the old upper boxes.

## General pinned-site syndrome criterion

For any length n≥2 cap-three tape with a pinned literal 1 at
index j (zero-based), put h=max(j,n−1−j). With a given parity
word p, set a equal to its [Lucas band length](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8832efb25c0b3f489).
All windows contain j if and only if a≥h+1. Indeed they
have length a, the first starts at 0 and the last at n−a.
Thus if a≥h+1 the pinned nonextreme sets every term to zero.
If a≤h, take a window that avoids j, make its z marks
one and all other z marks zero. This opens that one window
only, since every window has the same length. It yields
apex 2 (the apex parity is even because a<n).
These z choices correspond to cap-three magnitudes of
the given parities, with the pin unchanged.

Equivalently a parity word can evade the pin if and only
if Δ^h p=0 on the remaining finite row, over F₂. Thus the
fewest parity flips from an observed p are the minimum
number of allowable columns of the matrix Δ^h whose XOR
equals its current syndrome, with column j unavailable.
This is an exact shortest subset-XOR problem. With
b=n−h syndrome bits, scan columns keeping the least cost
at each syndrome: skip or add each column once. Cost
O(n 2^b), independent of the number of possible magnitudes.

## Exact named-cone certificate

Use the earlier cut in [the joint trajectory audit](https://github.com/eliottcassidy2000/math/commit/313112e14d0080c48e638c5872f455062f846c5a).
The parity word is

    010110000100010001000100110011111000100110010.

Here n=45, j=9, h=35. Encode the syndrome row by bits with
the left entry least significant. The target is 477,
and the columns in order 0 through 44 are

    1,3,7,15,30,60,120,240,480,960,896,768,512,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,3,7,15,30,60,120,240,480,960,896,768,512.

No column or XOR of two columns (excluding index 9) equals
477. Columns 0,5,8 do: 1 XOR 60 XOR 480 = 477.
After those three flips the band length is 34 and the
window starting at 10 avoids the pin. The cap-three integer
word obtained by opening it and no others is

    112111221100030003000300330033333000300330032.

Its index 9 is 1 and its depth-44 entry is 2.
The syndrome calculation describes allowed changes to this
boxed integer tape, not realizability from edited primes.
