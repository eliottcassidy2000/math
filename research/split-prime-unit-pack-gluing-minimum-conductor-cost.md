# Exact index cost for split-prime gluing that protects a subfield

Use the [protected-field split-prime order](https://github.com/eliottcassidy2000/math/blob/e0c901efeb2605884c53d2ef0e8ce5de0e021ac7/research/split-prime-density-gluing-preserving-unit-packs.md): K/Q is finite abelian Galois, G its group, N=Gal(K/E), and q is completely split. A partition of G, refining the cosets of N, defines R: the integers whose residues at q are constant on its blocks. This retains O_E and all its units. The index [O_K:R] is q^c, where c is the sum of |B|−1 over blocks B.

For a prescribed translation stabilizer H, set J=H∩N. The exact minimum exponent c is:
* 0 if H=G;
* |H|(1−1/ell) if H is proper and |J|>1, where ell is the smallest prime dividing |J|;
* |H| if J is trivial and N has an element of order greater than two;
* 2|H| if J is trivial and N is elementary abelian of order at least four;
* infeasible in the remaining cases (proper H, J trivial, |N|≤2).

## Lower bounds: pay for an orbit, not a single overlap

For proper H the partition must have a nonsingleton block. Take an H-orbit of such blocks with representative B and let D≤H be the translation stabilizer of B. Because B lies inside an N-coset, D≤J. Translation acts freely on the elements of B, so |D| divides |B|. The exponent cost of this orbit is |H|(|B|−1)/|D|. If D is nontrivial this is at least |H|(1−1/ell); if D is trivial it is at least |H|.

If J is trivial and N has exponent two, an exponent less than 2|H| would consist of exactly one orbit of pairs. A pair B={x,x+a} has 0≠a∈N, and translation by a fixes every pair in this orbit (G is abelian) and permutes the remaining singleton blocks. Since a∉H, this does not realize H. Finally if |N|=2, the same involution preserves every partition refining the two-point fibers; if |N|=1 all blocks are singletons.

## Constructions attaining each cost

For |J|>1 choose a subgroup D≤J of order ell and take the nonsingleton blocks to be the D-cosets inside H. The union of all nonsingleton blocks is H, which forces the full stabilizer to be exactly H. Its cost is |H|(1−1/ell).

For J trivial choose B⊂N of size two with trivial translation stabilizer if N has an element of order >2 (take {0,a}), or any three distinct elements of N if it has exponent two and size ≥4. The latter set has trivial translation stabilizer by its odd size. Take the nonsingleton blocks to be h+B for h∈H. They lie in distinct N-cosets. A stabilizing translation must send B to one of these translates and therefore belong to H. Costs are respectively |H| and 2|H|.

For the protected golden field inside the real sextic compositum in the earlier example, H trivial and N of order three, so gluing a single pair at 29 has the smallest possible index: 29. For a protected subfield of relative degree four with N a Klein four group, attaining trivial H requires index at least q², and a glued triple realizes it. The two regimes separate the order-two involution from the three-port overlap, with the same protected unit bank. This optimizes the index in the single split-prime partition model only; it does not optimize the field discriminant or claim an absolute Frobenius construction.
