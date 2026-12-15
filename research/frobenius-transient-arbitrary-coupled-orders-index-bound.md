# Arbitrary coupled Frobenius staircases still pay a marked index

The [isolated-coordinate uniformizer calculation](https://github.com/eliottcassidy2000/math/blob/c978327dfb278a3478b71b8b06477ea0d20befe7/research/frobenius-transient-uniformizer-ideal-sharp-index.md) gives an exact index for separate coordinate ideals. This result does **not** assume the order splits into such ideals: it bounds *every* order realizing the same named shift, and is sharp when p is at least the total rank.

Let K/Q_p have ramification index e and residue degree f, A=Q_p×K^r, Ω=Z_p×O_K^r, and let the named endomorphism be φ(a,x₁,…,xᵣ)=(a,a,x₁,…,x_(r−1)). Suppose any unital full Z_p-order O in A admits this endomorphism as a Frobenius lift, so φ(x)≡x^p mod pO. Put d=1+ref, k=ceil(log_p d), and s=ceil(e/(p−1)). Then
```
log_p [Ω:O] ≥ f [ r s + e sum_(j=0)^(r−1) floor(j/k) ].
```
In particular the order-index exponent is at least of size r²/log r for fixed K,p as r tends to infinity, even with arbitrary off-diagonal coupling. When p≥d, k=1 and this matches the isolated-coordinate construction exactly. For the ramified quadratic golden frame at p=5 it proves that at r=1,2 the costs 1,4 are sharp among *all* orders realizing this marked shift, not only among orders given by uniformizer ideals.

## Proof

Every element of a finite order is integral, so O⊂Ω. Subtract its root coordinate using the scalar diagonal; this identifies O additively with Z_p⊕L, where L⊂O_K^r is a full lattice and simultaneously the kernel of projection to the root. The map on L is S=(0,x₁,…,x_(r−1)). On L/pL it is Frobenius. Since S^r=0, every element of L/pL is nilpotent. Thus O/pO is an Artinian local F_p-algebra of dimension d with nilradical L/pL and residue F_p. Its nilradical J satisfies J^d=0: the chain of nonzero powers strictly decreases until it is zero, by Nakayama, and J has dimension d−1. As p^k≥d, S^k L⊂pL. No rearrangement of rational factors or diagonalization of the lattice was used.

Filter L by its first i−1 coordinates vanishing. Let L_i be its image in the ith coordinate at that stage, a full lattice in O_K. The index exponent is the sum of those of the L_i, by the induced filtration on the quotient. For x with first i−1 coordinates zero, the ith coordinate of Sx−x^[p] is −x_i^p; all earlier ones are zero. As this difference lies in pL, the map t↦t^p/p carries L_i into itself. If any nonzero t had uniformizer valuation below e/(p−1), each iteration v↦pv−e would decrease without bound. This contradicts L_i⊂O_K, so L_i⊂π^s O_K. Moreover the kth shift has first i+k−1 coordinates zero and moves the marked value unchanged to coordinate i+k. The inclusion S^kL⊂pL gives L_i⊂pL_(i+k) whenever i+k≤r. Consequently L_i⊂π^[s+e floor((r−i)/k)] O_K. Sum the index contributions f times these uniformizer depths to prove the result.

The diagonal uniformizer profile with depths s+e(r−i) still supplies the upper bound for every r; for k>1 this leaves a gap where true coupled orders might help. The estimate concerns the finite local marked shift and does not supply its global height comparison. It uses the [eventual unramified image](https://github.com/eliottcassidy2000/math/blob/484c0821f9812debc27d97ccc8ef71ecba0c5e04/research/frobenius-lift-eventual-unramified-core-ramified-staircase.md) only to motivate the precise test, not as a replacement for the integral filtration.
