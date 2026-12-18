# The integral Frobenius-overlap spectrum for every truncation K ≥ q

This extends [the exact q-truncation formula](./absolute-shtuka-frobenius-overlap-complete-smith-cyclotomic-gluing.md) and [the formula for multiples of q](./absolute-shtuka-frobenius-overlap-multiple-truncations-smith.md). Here K≥q is arbitrary, including the short nonmultiple dyadic gaps where a scalar divisibility estimate alone is insufficient.

For q=p^a and N=K−1, write e_i=(p−1)p^(i−1) and s_i=p^(i−1)−1. For each i from 1 to a, divide N−s_i=e_i t_i+r_i with 0≤r_i<e_i. The R=Z_p module R[X]/(X^K,(1+X)^q−1) has one free slot and the following finite Smith slots from branch i:

    e_i−r_i copies of a−i+t_i,
    r_i copies of a−i+t_i+1.

In particular K=10,q=9 gives five 1s, one 2, one 5, one 6 and one free slot.

## Seam reduction with an arbitrary high remainder

As in the q case, the nonconstant part is the cokernel of X^N on B_a=R[X]/(((1+X)^(p^a)−1)/X). Induct on i for fixed N, proving the branch rule with q replaced by p^i as long as N≥p^i−1. For i=1 the single cyclotomic DVR has x^e=p times a unit; multiplication by x^N has the claimed floor and ceiling slots, by writing x^N as p^t x^r times a unit and reducing modulo p. In particular its least exponent is floor((N−s_i)/e_i); we maintain that lower bound at each step.

For i≥2 set d=p^(i−1), e=e_i, s=d−1, O=R[X]/Φ_(p^i)(1+X), L=B_(i−1), and M=multiplication by X^N on L. The already established fiber product is O×_(Fp[X]/X^s)L. Write an element as (x^s u+Jv,v), where J lifts the representative of v of degree <s. The map is represented in the (u,v) coordinates by

    (x^(N−s) (x^s u+Jv−x^(−N)J(Mv)), Mv).

Two estimates suffice. First, J(Mv) is in x^(N+s)O, so T=J−x^(−N)JM still gives the original residue identification mod x^s. Second, M(L) ⊂ p^ceil((N−s)/e)L. Then the normalized top map [x^s,T] is surjective, and its kernel projects exactly to pL. Split that surjection over R. On any chosen splitting the bottom map is divisible by p^ceil((N−s)/e), so it extends through the top image x^(N−s)O to all O: x^(−(N−s)) O⊂p^(−ceil((N−s)/e))O. Clear it by a bottom row operation. The result is the direct sum of multiplication by x^(N−s) on O and pM on L. The floor and ceiling slots of the first summand come from the DVR as in the base case. The lower slots have gained one p.

## The two estimates, including the dyadic gap

Put N_0=pd−1=e+s, and write N=N_0+u, u≥0. The induction bound on M in the lower lattice is ℓ=p+1+floor(pu/e), since its branch degree is e/p and common length d/p−1. The minimum on the new branch is floor((N−s)/e)=1+floor(u/e); the lower slots, even before their extra p, exceed it, keeping the induction bound.

For p≥3,
    ceil((N+s)/e) ≤ 2+ceil(u/e) ≤ ℓ.
This proves both estimates, using that a scalar p^ℓ has x-valuation eℓ. For p=2 and u≥e/2 use instead
    ceil((N+s)/e) ≤ 3+ceil(u/e) ≤ 3+floor(2u/e) = ℓ.
For p=2 and 0≤u<e/2 the scalar estimate gives M_0=multiplication by X^N_0 on L divisible by p³, by induction. Since M=X^u M_0 and L/p=Fp[X]/X^s, the reduction of M/p³ has image in the ideal (X^u). Therefore J(Mv) has x-valuation at least min(3e+u,4e)=3e+u, which is at least N+s=3e−2+u. The second estimate still follows from p³ because ceil((N−s)/e)≤2. This proves the two estimates across the previously untreated short dyadic gaps.

Iterating now adds exactly one p per seam above each branch. No numerical coincidence involving K modulo the ramification degree is needed. At short dyadic gaps it is the marked *location* of the surviving mod-2 term, not its valuation alone, that makes the elimination integral.
