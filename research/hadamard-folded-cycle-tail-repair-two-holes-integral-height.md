# Exact two-hole terminal repair and integral height on the folded odd-cycle lattice

23 December 2026, pure mathematical pass 165. [Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000165-ram-nondeterministic-linear-time/README.md) supplies only the general idea of reserving a small terminal witness to reconcile a large marked construction. We do not analyze its computational proof or any coded-caching technique.

Continue [the exact folded-cycle residue fibers](https://github.com/eliottcassidy2000/math/commit/590d186f583a5042496db8e250c1188ad85966e3). Set odd N=2m+1. After conjugating the previous integral H=2I+A_m by the alternating-sign diagonal, obtain B with diagonal 2 except terminal 3, adjacent off-diagonal -1. Its cokernel C_N has charge x -> sum j x_j mod N, and x has an integral preimage y=B^-1 x exactly when this charge is zero. Keep the SAME coordinate frame throughout.

## One reserved terminal bank

Retain arbitrary signs x_j=+/-1 on the first m-L positions and allow the last L signs to be chosen, with 0<=L<=m. Define the bank to be universal if every prescribed charge modulo N can be obtained no matter the frozen prefix. This is equivalent to the set of subset sums of the last L weights j covering Z/N (affine translation and multiplication by 2 are bijective). Multiplication by -2 sends those weights modulo N to 1,3,...,2L-1.

**The two-hole lemma.** For L>=3 the ordinary subset sums of the first L positive odd integers are precisely

    [0,L^2] intersect Z, except 2 and L^2-2.

Proof by induction from L=3 (sums 0,1,3,4,5,6,8,9). Adding 2L+1 unions this set with its translate. The two intervals overlap for L>=3. The old upper hole L^2-2 is covered by the translate, since the difference (L-3)(L+1) is neither excluded hole of the old set. The new lower translated hole 2L+3 lies in the old interval and is neither old hole. Only 2 and (L+1)^2-2 persist. The total is a square, so this is a literal odd-row Young staircase.

**Sharp universal bank.** For odd N>=7 and L>=3, the bank covers all possible charges iff

    L^2 >= N+2 AND L^2 != N+4.

If L^2<N+2 then residue 2 cannot occur, since its first alternate representative N+2 is out of range. If L^2=N+4 that alternate representative is precisely the second hole, and 2+2N is out of range. Otherwise L^2>=N+2 ensures every standard representative 0,...,N-1 is present except possibly 2 (the upper hole is >=N); and 2 has its alternate representative N+2 present. L=1 or 2 cannot cover N>=7. Thus the optimal suffix length is ceil(sqrt(N+2)), with one extra coordinate exactly when its square is N+4. This length is always <=m for odd N>=7 (check N=7,9 directly; thereafter the inequality is immediate).

Examples:
- N=7: L=3, first square 9=N+2, all seven charges attainable.
- N=21: L=5 would give 25=N+4, missing residue 2 twice (2 and 23). L=6 is necessary and sufficient.
- Further exceptional rungs N=45,77,117,... are exactly odd squares minus four with square root >=5.
- At N=27, optimal L=6 (36), no additional exception.

Thus 7 and 21 acquire a second exact, but still distinct, geometric relationship: the first full signed range at 7 and the first square-tail excess at 21. This does not equate the bank with Hamiltonian path counts.

## Height in the fixed frame

The Green function is explicit:

    (B^-1)_(ij) = min(i,j)*(N-2 max(i,j))/N.

Verify each column by the piecewise-linear difference equation, left boundary y_0=0 and right ghost y_(m+1)=-y_m; its kink contributes precisely the unit source. In particular it is positive. For any sign vector x the absolute rational coordinate bound is

    |y_i| <= u_i := sum_j (B^-1)_(ij)
                  = i*(N^2+1)/(4N) - i^2/2.

This is the solution of B u=1. For integral y the bound sharpens to floor(u_i). Now replace only the last optimal L signs to produce zero charge; the preceding theorem ensures existence for ALL frozen prefixes, with arbitrary target charge (zero for an integral inverse). For any i, the corresponding change of its rational inverse coordinate is at most

    2 sum_{j=m-L+1}^m (B^-1)_(ij)
    <= sum_{j=m-L+1}^m (N-2j) = L^2,

because max(i,j)>=j and min(i,j)<=j<N/2. This bounds the repair in the SAME marked Green frame, without normalizing after each local comparison. In particular start from all signs +1, whose inverse is u, and repair only the terminal bank. The resulting integer solution has

    max_i u_i - L^2 <= ||y||_infty <= max_i u_i.

The lower inequality follows by reading the coordinate where u is maximum, even if the bound is negative on small cases. Thus the largest attainable integral height on signed charge-zero lifts is N^2/32+O(N), as L^2=N+O(sqrt(N)) and max u_i=N^2/32+O(1). Conversely every sign vector, before or after repair, has the same exact upper bound max u_i, giving a sharp leading constant.

For a positive starting sign vector and a coordinate i no greater than the first reserved index, the repair loss is precisely (2i/N)t, where t is the ordinary subset sum of the odd tail weights corresponding to the flipped indices. If the desired residue of t is r, the least loss with the prefix unchanged is therefore read from the two-hole set: choose the smallest nonnegative representative r+kN in [0,L^2] excluding the two holes. This pins the charge, physical lift and height together on the same frame.

11,017 exact integer tests of the subset sums and modular range criterion for L=3,...,25 and odd N=7,...,2L^2+1. The proofs do not rely on enumeration.

## Connections

- [Folded odd-cycle spectral divisor lattice](https://github.com/eliottcassidy2000/math/commit/2deeb61d59c9b5924b7855ba961948a3087d94da) gives the actual cyclic torsion, not merely a congruence.
- [Exact Ramanujan signed fibers](https://github.com/eliottcassidy2000/math/commit/590d186f583a5042496db8e250c1188ad85966e3) gives full-range threshold; here a specified suffix is reserved for integral lift repair.
- [Exact marked dyadic interval tariff](https://github.com/eliottcassidy2000/math/commit/be7b65381d235e95d636645bc0ee910e50255211) shows the price of an aligned reserve, while these odd rows give two exact holes.
- [Euclid signed zero-sum binary folding peak](https://github.com/eliottcassidy2000/math/commit/3ceccd6219f620f3c06a1708bb936af38358d6bc): peak real mass after arbitrary permutation is a different problem from bounding the inverse's integral coordinates with a fixed prefix.

A finite integral repair-height theorem, not a cross-prime product inequality or complete absolute shtuka.