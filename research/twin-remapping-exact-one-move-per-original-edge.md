# Delete every twin edge at the exact minimum number of moves

The [sparse remapping of the prime list](https://github.com/eliottcassidy2000/math/blob/9bd4206ad2b9c4b311540209f2bc6c56e1563bb2/research/gauss-hardy-littlewood-guth-maynard-pinned-window-and-growing-wheel.md) deletes all fixed gaps with an upper bound on the number of moves. If only the pinned gap 2 is to be deleted, there is an exact lower-cost remapping: **move one member of each actual twin pair and no other large prime**. It preserves residues modulo every fixed modulus eventually and can keep the displacements below any prescribed slowly growing scale. It need not be increasing on the moved primes.

Above 7, the graph of gap-two pairs is a matching: three consecutive odd positions cannot all be prime since one is divisible by 3. Designate just the upper endpoint of each such pair. Any eventually twin-free modification retaining all unmoved primes has to move at least one endpoint of each pair sufficiently far out. We now place the designated endpoints so no new twin edge can appear.

## Replan the slots only when the wheel grows

At stage j fix W=j!, and choose three distinct odd primes s₀,s₊,s₋ outside W. Put Q=s₀s₊s₋. Reserve only target slots y satisfying

    y≡0 mod s₀,   y≡−2 mod s₊,   y≡2 mod s₋.

Far enough out, y and both y±2 are composite. Within a block, all reserved slots have one common residue modulo Q, and any requested congruence y≡p mod W leaves one slot class modulo WQ. Target slots are restricted to the block interior by at least three sites, so targets from different blocks cannot be at distance two, even when their Q differ.

For each fixed j, there is a fixed length H_j such that in *any* block of length between H_j and 2H_j, sufficiently far out, the designated old endpoints number less than half the number of available slots **in each** residue modulo W. To see this, choose a separate finite sieve wheel S using primes ℓ≥5 with ∏_(ℓ|S)(1−2/ℓ)<1/(8WQ). Designated upper endpoints satisfy both p,p−2 prime, hence avoid 0 and 2 modulo each of these fixed primes once p is large. The count in a block of length L is at most L/(8WQ)+S. Each reserved slot class has at least L/(WQ)−O(1) interior positions. Increase H_j to absorb the fixed errors. This argument does not assume any asymptotic for twins.

Partition successive dyadic epochs into integer blocks of lengths between H_j and 2H_j. Let j grow slowly enough that all these requirements hold and H_j is below any specified diverging displacement budget (up to a factor of two). This is possible by increasing the epoch of each stage change. Within each block assign distinct slots to all designated endpoints of the appropriate residues. All targets are composite and no untouched original primes coincide with them or sit at distance two. Targets within a block are separated by Q, and targets in different blocks by the padding. Each original twin edge lost its designated endpoint. The map respects W, and every fixed modulus eventually divides W.

## Coupling bounds

The number of moves is exactly the number of designated upper endpoints, with only a finite initial exception. For a given actual interval start x, the counts of both lists at *all widths* H≤H₀ agree unless (x,x+H₀] contains a moved departure or arrival. A point rules out at most H₀ start sites, so the exceptional count is ≤2H₀ times the local number of moves (on the source range enlarged by H₀ and the maximum displacement). For a fixed H this can also be bounded by summing 2 min(H, displacement) per move. Eventual residue preservation gives the same bound for vectors of all counts in a fixed modulus.

Each coordinate block retains its total number of points, so the sorted lists have matching global indices across block boundaries. A length-r indexed tape at the same rank is unchanged unless it meets a modified block. Each such block can spoil at most O(H_j+r+1) start indices, and every modified block charges at least one actual twin endpoint. The same holds for all Gilbreath folds within an unchanged tape. These bounds depend on the **actual twin count**, not on a larger bank of all neighboring gaps. This is a sharp adversarial alteration of the prime list for a fixed pinned edge, not a claim about the actual twin asymptotic or the original prime wall.
