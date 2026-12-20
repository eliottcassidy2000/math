# One primorial cap and one start phase for a full dyadic block

The [two-low triangular ramps](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md) and [their non-dyadic optimization](https://github.com/eliottcassidy2000/abstract-structures/blob/8263bef3554570ab7a55f8b71ec2331e8f160265/abstract-concepts/gilbreath-triangular-ramp-exact-all-depth-endpoint-scores.md) have two high marks. The [single-seam monotone attainer](lagrange-gilbreath-near-top-cycle-walk-mod-three.md) can instead be moved into the primorial cap class. This retains apex H−2 at *every* depth of a full dyadic block with the same left half-gap prefix and exactly the same set of permitted start phases on the common wheel.

Let B be a power of two and let H>2B+2 be any integer divisible by all odd primes at most 2B+1. For every B<n≤2B use the prefix
```
H−B, H−B+1, …, H, 1, 2, …, n−B .
```
There are n+1 raw positive half-gaps. The first difference row is all ones except at index B, where it is H−1. Subtract one from that entire row before differencing. The remaining apex is H−2 times the Lucas bit at B in row n−1. It is one throughout B<n≤2B. The smaller endpoint distance to {0,H} is n−B; in particular the dyadic right endpoint 2B attains B, although it lies in the gap of the two-low chart. This is a construction, not a claim of global optimality in H≡0 mod 3.

## The common wheel and its exact mass

Place the center immediately after gap H, and let z be the residue of its prime site in half-gap coordinates. The left offsets over j steps are −jH+j(j−1)/2 for 0≤j≤B+1. The right offsets are j(j+1)/2 for 0≤j≤n−B. When p divides H, these are precisely the union of the triangular residues T₀,…,T_B, independent of n. For an odd prime p≤2B+1 the set is saturated: completing the square shows its image has (p+1)/2 residues, all already represented through T_((p−1)/2). Thus the same allowed center phases work for all depths, with exact local condition
```
χ_p(1−8z) = −1.
```
On the common odd wheel Q=∏_(3≤p≤2B+1) p the number of legal center phases is exactly ∏_(3≤p≤2B+1) (p−1)/2. For p≡3 mod 4 the local phase set is one marked in- or out-neighborhood in a Paley tournament, with the direction fixed by the square class of −8. For p≡1 mod 4 it is a marked complementary neighborhood in the Paley graph. These are coordinatewise tests on the same CRT start, not independent choices at each depth.

Primes above 2B+1 cannot be exhausted even by the longest word: it has just 2B+2 prime sites, and the next odd prime is larger. The full offsets are even, so parity poses no obstruction. Thus the longest word is all-prime-admissible. Conditional on an actual consecutive-prime realization of that longest word, its shorter prefixes would give all of the indicated apex heights for the same start. This does not establish that there is such a realization.

Direct replay evaluated the apex and the triangular occupancy for B=1,2,4,8,16,32,64,128, all depths in each block and all odd wheel primes: 9,601 depth–prime checks.
