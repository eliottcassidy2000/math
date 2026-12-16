# Exact prime-wheel dilation of the reflected height-16 Gilbreath lift

The [exact-terminal reflected integer lift](https://github.com/eliottcassidy2000/math/blob/bb9160b9879c5cc2dbdd00229c51f981eeddbfef/research/gilbreath-exact-00100-reflected-bounded-sixteen.md) has terminal row (0,0,1,0,0). The earlier [mod-3 obstruction](https://github.com/eliottcassidy2000/math/blob/2af2e6f0e0feb736b7900cca387b4794e471a/research/weil-gilbreath-reflected-lift-dyadic-prime-wheel-obstruction.md) was for a different, closely related reflected lift. For this exact-terminal one, write w_d for the outer row at depth d and try the half-gap pattern a+q w_d, uniformly shifted and multiplied, with a>0 and q a positive odd integer (so the terminal flag remains odd).

For **every d≥10** there exists a shift making the offset pattern prime-admissible if and only if q is divisible by
```
  3  if d ≡ 0 or 3 mod 4;
 21  if d ≡ 1 or 2 mod 4.
```
In particular the exact-terminal unit lift is obstructed as well. The mod-7 cost is invisible in the simpler two-flank mod-3 test. Moreover **every** successful shift is divisible by every odd prime at most d−3. This forces the shifts in this particular family to grow with depth, even though the oscillation of the lifted tape stays bounded.

## Compress the zero plateau, keeping both ends

The explicit two-diagonal recipe gives, at depth d≥10, d−4 consecutive zeros between the head and the final pair (8,2) or (8,6). If p≤d−3 is odd and p does not divide a, the corresponding repeated full gaps 2a walk through all residues mod p in p−1 steps. Thus a successful shift must be zero mod p. With that condition, admissibility for p is read by deleting every zero from w_d and inspecting its partial sums mod p. The full-gap factor 2 is a unit and can be left off.

The partial sums of the four compressed rows, including the origin, are:
```
d mod 4   partial sums before dilation
0         0,1,5,15,31,39,45
1         0,1,2,3,5,11,27,43,51,53
2         0,1,3,6,10,16,32,40,46
3         0,1,4,10,20,36,52,60,62
```
All four lists cover mod 3. The middle two cover mod 7, and the others miss at least one residue. None covers mod 5. No prime p≥11 can be covered by a list with at most ten members. If p∤q, dilation permutes residues and cannot fix coverage; if p|q, it collapses the offsets mod p. Since p=3,7 meet the plateau cutoff at d≥10, this proves necessity of the listed factors.

For sufficiency choose a to be any positive multiple of all odd primes through d+6. Then every prime p≤d+6 is exactly a compressed test as above (p=2 is automatic), and larger primes cannot be covered by the d+6 offsets. This proves existence, not a claim that every shift divisible by the mandatory smaller primorial succeeds.

## Scope for actual prime gaps

The dilation keeps the final flag odd and multiplies its magnitude from 1 to q. Starting at the next difference row, the translation a disappears and the integer lift has cap 16q. The original half-gaps do not have this cap. If one assumes Dickson's conjecture, each admissible pattern here can occur as consecutive prime gaps at some high prime block: assign each unused offset between the listed offsets a different prime larger than the total span, force that offset composite by CRT, and apply the prime-tuples conjecture to the retained forms on the resulting progression. The chosen guard primes cannot divide retained forms because the offsets are distinct modulo each guard. This last interpretation is conditional, is not about a unit flag with prime input, and is not a statement about the anchored prime-2 wall.

The archive's [marked boundary distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) is literal here: discarding either boundary of the zero plateau can erase a prime obstruction even when no integer dynamics in the remaining strip changes.
