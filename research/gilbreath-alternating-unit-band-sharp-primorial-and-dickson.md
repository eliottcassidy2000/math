# Alternating unit half-gap bands: the exact primorial threshold

The [wheel-15 exclusions](https://github.com/eliottcassidy2000/math/blob/9a5902e29f44bf44a6848cf8a63994138be37d3f/research/gilbreath-unit-half-gap-differences-wheel-15-first-exclusions.md) impose a single starting gap across the board. Here one subfamily of the same exact unit branch admits a closed all-prime threshold and a conditional consecutive-prime lift.

Take 2m primes or candidate primes, m≥1, with half-gaps alternating g,g+1 starting at g≥1. The two lanes are
```
x + j(4g+2),  x + 2g + j(4g+2),        0 ≤ j < m.
```
Write Q=product of odd primes ≤m. At an odd p dividing 2g+1 the two lanes collapse to at most two residues, so a residue is missed. At p=2 all offsets have the same residue. At any odd p not dividing the step, put h=2g/(4g+2) mod p in [0,p−1]. Normalize the two lanes to I=[0,m−1] and I+h on the cyclic p-clock. For m≥p they fill the clock. For m<p they fill it iff both gaps between starts have length at most m, i.e. p−m≤h≤m. Therefore:
- Every odd p≤m must divide 2g+1.
- For m<p≤2m, either p divides 2g+1 or the start offset h must be outside [p−m,m].
- No p>2m can fill the p-clock.

This gives a sharp *test* for each g, not a claim that the smallest multiple of the lower primorial always passes. Choosing 2g+1 equal to the odd primorial through 2m always passes. Hence for every m there is a fully admissible offset tuple in this exact branch. More precisely the least gap is found by searching odd multiples of the smaller primorial through the larger primorial, with only middle-band tests. There is no universal maximum length for this alternating branch obtainable by local admissibility alone.

## Conditional upgrade to actual consecutive primes

Use Dickson's conjecture in its ordinary form: an admissible finite set of affine linear forms with positive leading coefficients is simultaneously prime at infinitely many integer inputs. For any one of the admissible offset tuples A above, take every omitted integer offset b between its endpoints. Choose distinct primes r_b larger than the entire diameter and require x≡−b mod r_b. CRT produces one progression x=x₀+Rn. At r_b all the desired forms x₀+Rn+a are nonzero since a−b is nonzero with absolute value below r_b. At other primes multiplication by R is invertible, so the original tuple's admissibility is unchanged. Dickson makes all desired forms prime infinitely often; every omitted offset is then composite for large n. Thus this particular branch has arbitrarily long **actual consecutive-prime** occurrences under Dickson, even though a finite calculation sees only short runs.

Each such band has all absolute half-gap differences equal to one, followed by a row of zeros in the band interior. This builds a locally admissible and conditionally prime low-height region, not a failure of Gilbreath and not a proof of its leading boundary. The two lanes also give a marked 2×m residue matrix: collapsing each lane to an unordered distinct-count loses which starting-gap phase made the union cover the clock.
