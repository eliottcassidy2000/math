# Adjacent cyclic windows: sharp coherent energy floor and exact difference

Source [000103](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000103-o2h-constant-loss/README.md) motivates coherent addition versus separate read energies. Here we give a purely mathematical cyclic Hilbert-space theorem; not a quantum reduction or applied cryptographic procedure.

For a cyclic sequence v_j in a complex Hilbert space (j mod n), put W_L(j)=Σ_{a=0}^{L−1} v_(j+a). Fix positive weights A,B. For all n,L≥1,
   AΣ_j||W_L(j)||²+BΣ_j||W_(L+1)(j)||² ≥ [AB/(A+B)] Σ_j||v_j||².
The constant is sharp uniformly over n and L. Moreover the coherent same-start difference W_(L+1)(j)−W_L(j)=v_(j+L) recovers every original vector exactly. One window alone can have a nontrivial kernel whenever gcd(L,n)>1. Thus a pair of adjacent clocks repairs both exact reconstruction and a uniform stability floor, while no phase reconciliation is required for the lower norm bound.

Proof. Fourier diagonalization on cyclic shifts reduces to z=e^(2iθ), θ=πk/n, where multiplier of W_L is (1−z^L)/(1−z). For z≠1,
   A|W_L multiplier|²+B|W_(L+1) multiplier|²
   = [A sin²(Lθ)+B sin²((L+1)θ)]/sin²θ
   ≥ [A+B−sqrt((A+B)²−4AB sin²θ)]/(2 sin²θ)
   = 2AB/[A+B+sqrt((A+B)²−4AB sin²θ)] ≥ AB/(A+B).
The middle bound follows by writing cos double angles and taking the largest real part of A+B e^(2iθ) times a phase. At z=1, the value A L²+B(L+1)² is larger. Parseval gives the theorem.

Sharpness: fix a growing integer L and choose θ near π/(L+B/(A+B)), with mesh π/n fine enough that the error is o(1/L²). Then Lθ=π−(B/(A+B))θ+o(θ), and (L+1)θ=π+(A/(A+B))θ+o(θ). Substitute to get the limiting value AB/(A+B). Such mesh choices exist by taking n≫L²; a pure frequency vector realizes the eigenvalue. For equal weights one can instead choose n=2L+1 and k=2, giving the exact lower expression 1/(1+cos(2π/(2L+1)))→1/2. Under total weight A+B=1 the best universal floor is 1/4, uniquely at A=B=1/2.

For arbitrary multiple window lengths L_1,...,L_s the joint exact kernel is the span of nontrivial Fourier modes z with z^(gcd(n,L_1,...,L_s))=1. This is an exact arithmetic criterion; mere coprimality need not give the uniform lower constant just proved for adjacent lengths. The DC contribution is distinguished: mean of W_L is (L/n)Σ v_j, and Jensen gives Σ||W_L||²≥L²||Σv_j||²/n. Equality precisely when all nonconstant surviving modes vanish. A second adjacent read rules out every hidden nonconstant common mode.

## Archive connections
- [branch-choice-coherence-versus-faithful-input-labels.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/branch-choice-coherence-versus-faithful-input-labels.md)
- [automorphism-tower-jordan-clock-survives-every-canonical-map.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/automorphism-tower-jordan-clock-survives-every-canonical-map.md)
- [cyclic-seam-clock-norm-and-averaging-denominator.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-seam-clock-norm-and-averaging-denominator.md)
Shared branch choice versus faithful labels explains why a coherent difference needs the same starting index. The incremented Jordan clock survives every canonical map despite determinant compression; here a single window may kill an entire phase orbit but the adjacent pair preserves it. Cyclic seam norm and averaging denominator distinguishes the invariant DC direction from integral splitting. Peer connection: the marked torus/clock scalar-distance results use gcd kernels and extra parity marks; the present result supplies an explicit dimension-uniform norm bound when the two clocks differ by one. No claim is made that these finite window reads solve Gilbreath or construct the global shtuka.
