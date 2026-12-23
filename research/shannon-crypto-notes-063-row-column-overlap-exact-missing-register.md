# Row/column overlap at finite precision: exact missing register

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000063-lpn-lwe-reduction-toolkit/README.md. Transfer only the abstract uniform matrix and marked linear maps. This is pure integral linear algebra and entropy, not a cryptographic application.

Over R=Z/p^k take square maps P,Q of dimensions m,n with (truncated) Smith exponents a_i,b_j in [0,k]. For uniform X∈R^{m×n}, observe L=PX and M=XQ. The natural overlap is Z=PXQ=LQ=PM. Let G be all pairs (L,M) individually feasible and agreeing on Z, and J the actually jointly realizable pairs. Then
    G/J ≅ ⊕_{i,j} Z/p^{δ_ij},
    δ_ij=k−max(a_i,b_j)−max(k−a_i−b_j,0)
         =min(a_i,b_j,k−max(a_i,b_j)).
Zero δ gives trivial factor. In particular local compatibility is not sufficient precisely when both charts have a nonzero proper exponent at the same cell. This is the exact finite overlap register.

Proof. Independently Smith-diagonalize left and right maps; basis changes in X and both observations are invertible, so each cell x is read as y=p^a x,z=p^b x. Individual feasibility means y=p^a u,z=p^b v where u,v defined modulo p^{k−a},p^{k−b}. A common preimage exists iff u−v=0 mod p^{k−max(a,b)}. Naive compatibility p^b y=p^a z only requires u−v=0 mod p^{max(k−a−b,0)}. Difference in lengths is δ. Map the naïvely compatible pair to this difference in the intermediate quotient: it is well-defined, surjective, and kernel exactly J. This proves the decomposition with no assumption of generic matrix positions.

## Exact entropy interpretation
Measured in log p units per cell,
    H(L)=k−a, H(M)=k−b, H(L,M)=k−min(a,b),
    I(L;M)=k−max(a,b), H(Z)=max(k−a−b,0).
All images of uniform linear maps are uniform, and coordinates independent after Smith changes. Since Z is a deterministic function of either observed side, conditional mutual information
    I(L;M|Z)=I(L;M)−H(Z)=δ
per cell. Thus the quotient G/J is exactly the information inaccessible to the natural shared product. Its order also counts the overestimate made by pricing only chart compatibility. One named normalized bit/digit row per δ is sufficient and necessary in the linear register sense (map to intermediate difference quotient).

For local exponents (1,3) at p=5 precision k=4, δ=1: the overlap product has zero entropy, but the two chart readings share a full base-five digit. At (1,1), k>=2 one digit survives indefinitely. At exponents zero on either side, no extra register. When k increases beyond a+b, δ stabilizes at min(a,b), even as total shared entropy increases. Over a composite modulus combine independent prime-power quotient coordinates by CRT.

## Three archive roots
- [crt-hamming-slice-raises-helly-order.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-hamming-slice-raises-helly-order.md): global slice compatibility requires a missing joint choice; here the exact count is an intermediate divisibility quotient.
- [crt-phase-exclusion-replaces-local-packing.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-phase-exclusion-replaces-local-packing.md): a local phase exclusion restores an actual shared parameter, not just marginal counts; the normalized difference is that parameter here.
- [collatz-overlapping-three-letter-endpoint-transfer.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-overlapping-three-letter-endpoint-transfer.md): three-letter endpoint transfer keeps the carry difference rather than merely the endpoint; the present δ precisely prices a missing normalized coincidence.

This strengthens prior joint rank/trace models and the peer radical-pair register by giving a Smith-exponent formula for the conditional information missing between left and right charts. It supplies a finite arithmetic gluing test, not a global shtuka or positivity theorem.
