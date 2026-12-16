# Escaping Collatz seeds are precisely the wandering chain-recurrent seeds

This complements the [two-height Lyapunov equivalence](https://github.com/eliottcassidy2000/math/blob/3e797b779d16eb40e80ad01ccb222ab109137e1e/research/collatz-two-height-compactification-lyapunov-equivalence.md) and [directed boundary-circle test](https://github.com/eliottcassidy2000/math/blob/90547756b13bd021bdd3b2cf0c02693b37093260/research/collatz-directed-boundary-circles-and-smooth-descent.md). In either the ordinary infinity compactification or the compactification retaining both parity and reciprocal height, one has an exact classification:

- The nonwandering integer seeds are precisely the periodic seeds.
- The chain-recurrent integer seeds are precisely the periodic seeds **and** the seeds whose forward orbit escapes.
- Every seed in a finite periodic basin but not on its periodic cycle has a finite positively invariant trapping set after one step. It is not chain recurrent.

Thus the gap between chain recurrence and nonwandering behavior is exactly the escape problem, without mixing it with possible new finite cycles. The theorem is descriptive, not a proof that the gap is empty.

## Direct proof

Use the shortcut map T and first consider X=N∪{∞} with its one-point compactification. T extends continuously by T(∞)=∞ because T(n)≥n/2. An epsilon-chain is a finite sequence with each successive point within epsilon of the image of the previous one; a point is chain recurrent if it can return to itself by a nonempty epsilon-chain for every epsilon>0. Nonwandering means every neighborhood meets one of its own positive-time images. Since each integer is isolated, nonwandering for a seed means exactly periodicity.

For an escaping seed n, follow its orbit to a point whose successor is arbitrarily close to ∞. The top of an incoming doubling chain 2^k n is also arbitrarily close to ∞. Jump from the successor's neighborhood to that large predecessor and follow the integer doubling chain forward down to n. This is an epsilon-return for every epsilon. In a finite periodic basin, a nonperiodic n never reappears in its forward tail; that tail is a finite invariant set of isolated vertices. For epsilon smaller than their isolation radii, every chain from n is forced to follow its ordinary orbit exactly and cannot return.

Now keep both marks: take the closure of (n,1/n) in Z_2×[0,1]. On the boundary use the continuous 2-adic map T. Its parity itinerary is the one-sided binary shift: a parity word of length l selects one residue mod 2^l; this follows inductively from the two inverse branches, each of which specifies one new parity bit. The full shift is chain transitive. Concretely, to go by an arbitrarily small chain from boundary x to y, choose a sequence agreeing with shift(x) in its first l bits and with y from position l onward. Jump to it, then apply l exact shifts. Given epsilon, l can be chosen to make the first jump smaller than epsilon by uniform continuity of the parity coordinates and their inverse.

For an escaping integer n in this marked space, follow the real forward orbit until you can jump to the boundary copy of its next vertex (the only lost coordinate is 1/T^j(n)). Take a small chain on the boundary to (0,0). The marked vertices (2^k n,1/(2^k n)) converge to (0,0), since both coordinates do; one more small jump reaches the reverse doubling chain and returns to n. The finite trap proof for other nonperiodic seeds is unchanged. All boundary points are themselves chain recurrent.

## A maximal strict height without assuming Collatz

On an integer in a finite basin with eventual cycle C set
```
F(n) = 2^(−distance_to_C(n)) / min(C).
```
Set F=0 on escaping integers and on the boundary. This is continuous on both compactifications. At any fixed positive threshold only finitely many cycle minima can qualify, and for each such finite cycle only finitely many bounded-distance predecessors qualify. The function is nondecreasing on all arrows and strictly increases precisely at nonperiodic seeds with bounded orbit. No continuous nondecreasing height can add a strict step at an escaping integer: the incoming doubling chain forces its value to be at least the common boundary value, while its escaping future forces it to be at most that value. For the decorated boundary, any continuous nondecreasing function on the binary shift is constant: it is constant along a dense forward orbit in the limit by monotonicity and continuity. Finite cycles of course require equality.

Thus even without settling Collatz one can construct a topological height with the **maximal possible set of strict arrows**; the missing proof is that every off-cycle positive seed belongs to that set and that the only positive cycle is the known one. The [horned-sphere marking lesson](https://github.com/eliottcassidy2000/abstract-structures/blob/4faead6b7fac62badc11c74121b4bee281406267/marked-tournament-projection/alexander-horned-sphere-marked-gluing-obstruction.md) applies to the distinction between an actual return and a return that uses a jump along the boundary. They have different arithmetic meanings even if the compact space admits both.
