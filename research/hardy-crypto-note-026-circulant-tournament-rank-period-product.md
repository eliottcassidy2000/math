# Cyclic 61/223 — 000026: full circulant tournament rank spectrum from deep binary periods
Source: [pinned code-equivalence opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000026-ekex-from-code-equivalence/README.md), high-level permutation symmetry only. Independent cyclic tournament classification, no code-equivalence computation or cryptography.

## Exact rank polynomial for all odd n
Take the circulant tournaments on Z/n (one oriented offset in each pair ±j), binary adjacency matrices. Let t=(n−1)/2 mod2. For every divisor m>1 of n define h_m=ord_m(2), and e_m=1 iff -1 belongs to <2> modulo m; φ(m) Euler totient. Their full rank generating polynomial is
    z^t product_{m|n,m>1,e_m=1} (2^(h_m/2) z^h_m)^(φ(m)/h_m)
        product_{m|n,m>1,e_m=0} (2 z^h_m+(2^h_m−2) z^(2h_m))^(φ(m)/(2h_m)).
Thus the minimum cyclic rank equals
    t+(n−1)/2+ (1/2) Σ_{m>1,e_m=1} φ(m).
This literally links tournament rank to modular multiplication periods and the named −1 inverse seam.

Proof: n odd implies x^n−1 is separable over F2, so diagonalize a circulant with the Fourier eigenvalues λ_k at n-th roots ζ^k. Binary coefficients force λ_(2k)=λ_k²; the tournament identity forces λ_k+λ_(-k)=1 for k≠0 and λ_0=t. Conversely these conditions give a binary circulant by inverse Fourier transform and correctly paired opposite coefficients; its diagonal vanishes because λ_0=t is the required coefficient sum. Frequencies of primitive order m form φ(m)/h_m Frobenius orbits of length h_m. If -1 belongs to <2>, inversion is the half-orbit shift, so λ+λ^(2^(h_m/2))=1 in F_(2^h_m). All its 2^(h_m/2) solutions are nonzero, all h_m eigenlines contribute rank. Otherwise orbits occur in inverse pairs. Choose λ in F_(2^h_m) arbitrarily: 0 or1 gives one zero orbit contributing h_m rank, the other 2^h_m−2 choices make both orbits nonzero contributing 2h_m. Choices independent over orbit pairs, yielding the product.

## Exact prime-size dividing line
For odd prime p, global minimum binary adjacency rank is attained by a circulant tournament iff ord_p(2) is ODD. When so attained there are exactly 2^((p−1)/(2 ord_p(2))) labeled cyclic choices at minimum rank. If the order is even, every circulant has rank p−1+t. Indeed the odd order case implies p=1 or7 mod8 (2 quadratic residue), matching the global octal minimum; even order gives full nonzero-frequency rank, strictly above global minimum for p>=3. Examples: p7 two minimal cycles, p23 two, p31 eight, p127 512; p17 all circulants rank16. All n27 circulants rank27, and all n125 circulants rank124, whereas n127 has minimum64. This is an exact 27/125/127 structure distinction rooted in the multiplication-table period of 2, not only magnitude.

## Census
All 16,382 circulant tournament offset boards for odd n3..27, direct F2 Gaussian elimination versus polynomial coefficients, agree. Selected composite outputs:
- n=15: r11:16, r15:112
- n=21: r11:8, r14:24, r17:248, r20:744
- n=25: r24:4096
- n=27: r27:8192
The counts concern labeled circulants (fixed cyclic order), not all cyclic isomorphism classes or all tournaments.

## Archive roots
- [Odd-clock all-binary circulant commutator carriers](https://github.com/eliottcassidy2000/math/blob/2f8c5872399a65a9d5c30d87e6de4b5ac3889fc5/research/gauss-odd-clock-all-binary-circulant-commutator-carriers.md): Frobenius orbit choices now give exact cyclic matrix rank.
- [Dyadic wedge binary rank and layers](https://github.com/eliottcassidy2000/math/blob/2f8c5872399a65a9d5c30d87e6de4b5ac3889fc5/05-knowledge/results/hardy_dyadic_wedge_exact_binary_rank_and_class_layers_20261211.md): named inverse pairs are precisely the missing period bit in the cyclic rank polynomial.
- [Paley/transitive Moser tower](https://github.com/eliottcassidy2000/math/blob/2f8c5872399a65a9d5c30d87e6de4b5ac3889fc5/04-computation/erdos_moser_trans_tower_kps2.py): cyclic rank distinguishes structural families without determining their path counts.
This extends the [full rank law](https://github.com/eliottcassidy2000/math/commit/dc625d95e5a5135b3f47ad7b093980198ce0e72e) to a symmetry-constrained subclass and connects Kaczynski's octal quadratic census with the user's modular multiplication periods. No cryptographic or Chan–Pak inference.
