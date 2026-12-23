# 033: Complete exterior tournament gauge torsion for prime-cycle families

Scope: [000033-pke-from-small-obfuscator](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000033-pke-from-small-obfuscator) is cryptographic; manifest only inspected. Independent lattice geometry extending [032](https://github.com/eliottcassidy2000/math/commit/99427c8986a6c7d9d43a56828e28feeb16ad4010).

Let p be an odd prime and π consist of k vertex cycles of length p. For the gauge lattice L_r=Λ^r(Z^{kp}/Z·1), write r=ap+b (0≤b<p). The torsion of coker(π-I) is exactly (Z/p)^{C(k-1,a)} if b is odd, and zero if b even. This covers ALL grades, not just r<p. One named prime-cycle block supplies the small-grade defect; complete p-cycles in the other factors determine its multiplicity.

## Proof
Let R=Z[C_p] and Q_0=R/Z·N, N=sum of group elements. The invariant vector across the k labeled copies R^k is (N,...,N). An integral invertible change of coordinates between copies sends this to (N,0,...,0), commuting with π. Thus the actual gauge lattice Q is Q_0⊕R^{k-1}. Exterior direct-sum decomposition gives
Λ^r Q=⊕_{b+s=r} Λ^b Q_0⊗Λ^s R^{k-1},
where 0≤b≤p-1.

In Λ^s R^{k-1}, the named wedge-basis subset orbits under C_p have length p or 1. Each full cycle subset has sign + since p is odd, and the fixed subsets are exactly unions of whole vertex cycles. Accordingly the exterior module is a direct sum of free R-orbit modules and a trivial summand of rank C(k-1,s/p) when p|s, zero otherwise. For a free integral G-lattice M, R⊗_Z M with diagonal π action is free over R: identify g⊗m with g⊗g^{-1}m. Thus the free-orbit summands contribute no Tate torsion; the trivial ones contribute exactly Λ^b Q_0 copies. By [032] that lattice has torsion Z/p for odd b, none for even b. Only b=r mod p contributes. This proves the assertion. The cokernel has no torsion at any other prime (averaging over a group of order p provides a norm inverse modulo other primes).

## Free rank, generating function
For the identity the trace on Λ^r Q is C(kp-1,r). For each nonidentity π^j, det(1+tπ^j | Q)=(1+t^p)^k/(1+t), whose coefficient is the exterior trace. The free rank is
[C(kp-1,r)+(p-1)[t^r](1+t^p)^k/(1+t)]/p.
This formula specifies the full Smith cokernel together with the torsion multiplicity. For p=5,k=3 total 14 grades plus grade0: torsion multiplicities at grades 1,3,6,8,11,13 are 1,1,2,2,1,1; all others zero. At p=3,k=9 (27 vertices), grades r=3a+1 have elementary 3-torsion rank C(8,a), attaining maximum 70 in grade13. The grade13/14 seam distinguished by the residue is literal, not a coincidence of sequence values. At p=5,k=25 (125 vertices), torsion lives in grades 1 or3 mod5 with multiplicity C(24,a), peaking at 2,704,156. Grade2 remains torsion-free in both models.

## Dictionary
This is the precise simplex/hypergraph refinement of the 27 vs125 Moore structures: full prime-cycle blocks produce a Pascal/Ferrers row in the number of torsion bits; the marked residual exterior grade produces the odd/even microcosm. The old overlapping Rule90 stencil, Zeckendorf/Ferrers rows, and tetragonal-to-pentagonal tiling transition are different shadows of this split. The peer’s exterior multiplication rank decomposition similarly isolates full pair slots. This is a theorem of cyclic modules, not an implication of Pollock or an absolute-shtuka existence result.
