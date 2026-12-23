# Cyclic 39/223 — 000004: the exact mod-8 minimum-rank tournament law
Source: [pinned fast FrodoKEM opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000004-fast-frodokem/README.md); only high-level matrix context. Independent binary-matrix and tournament geometry; no implementation or cryptanalytic method.

## General theorem
Fix a quadratic form q on F_2^n; its alternating polar form has rank 2s and radical R. Consider every binary matrix M with q(x)=x^T M x, not necessarily symmetric. Minimum rank d equals n minus the largest totally singular dimension. In particular d=s when q|R=0 and the nondegenerate quotient is split (Arf zero); d=s+1 otherwise. Exact number of minimizers is 2^{d(d-1)/2} times:
- split, q|R=0, s>=1: 2 product_{i=1}^{s-1}(2^i+1);
- nonsplit, q|R=0: product_{i=2}^s(2^i+1);
- q|R nonzero: product_{i=1}^s(2^i+1).
For q=0 the answer is one (rank zero).

Proof: the right kernel of M is totally singular. Conversely choose a maximum totally singular subspace K; choose its basis first. Set all columns corresponding to K to zero. The K row to complement block is forced by the polar form; the complement square block has its diagonal and symmetric sums prescribed by q. It has exactly 2^{d(d-1)/2} possible matrices. All must have rank d by minimality, hence kernel precisely K, with no duplicate counting.

If q vanishes on R, maximal-dimensional singular subspaces contain R and project to maximal-dimensional singular subspaces of the nondegenerate quotient. Their dimensions are s or s-1 in the split/nonsplit cases. Their counts follow inductively by flag counting: each singular nonzero point gives the quotient x^perp/<x> of the same type with s decreased by one, and each maximal subspace contains 2^w-1 nonzero points. The total nonzero singular points is 2^{2s-1} +/- 2^{s-1}-1, giving the displayed products (split s=1 has two lines; nonsplit s=1 has just zero). If q|R is nonzero, every maximal-dimensional singular subspace contains R intersect ker q, and modulo that space is uniquely a graph over a Lagrangian in the symplectic quotient: its radical coordinate is the linear function q restricted to the Lagrangian. Lagrangians are counted by product_{i=1}^s(2^i+1), by the same point flag recursion but with all nonzero vectors admissible.

## Tournament specialization
Every labeled tournament adjacency matrix is precisely a representative of the single form q(x)=binom(wt(x),2) mod 2: zero diagonal and M_ij+M_ji=1 for i!=j. Its polar matrix is J+I. If n is even it is nondegenerate; if odd its radical is the all-ones line and q on that line is (n-1)/2 mod 2. The signed weight sum is
    sum_x (-1)^q(x) = Re[(1-i)(1+i)^n]
                     = 2^{(n+1)/2} cos((n-1)pi/4).
Thus the minimum adjacency rank is EXACTLY floor(n/2) when n=0,1,2 mod 8, and floor(n/2)+1 otherwise. This is a genuine octal transition of tournament tilings, independent of labeling and not a numerological coincidence. With the above product, the number of rank-minimal *labeled* tournaments follows too: n=3 ->6; n=4 ->40; n=5 ->40; n=6 ->2880; n=7 ->8640. It does not enumerate their isomorphism classes or settle Chan–Pak.

## Replay
All 66,066 binary matrices in sizes 1..4; grouped into 1,098 quadratic forms; exact minimum rank and multiplicity agree for every form.

## Bridges
- [Gauss odd-clock Arf rule](https://github.com/eliottcassidy2000/math/blob/a41180eb1046f427c5fa4f15d00417cdd1e3a53a/research/gauss-odd-clock-shared-bit-unmarked-types-arf-rule.md): two quadratic types with identical polar rank, now a rank-minimum tournament dictionary.
- [Quaternionic V4 carry obstruction](https://github.com/eliottcassidy2000/math/blob/a41180eb1046f427c5fa4f15d00417cdd1e3a53a/04-computation/lrc14_quaternionic_arf_semantic_v4_carry_no_go_thm2887.py): the Arf bit survives after determinant polarization forgets it.
- [Base-thirteen septimal alternating carry rank boundary](https://github.com/eliottcassidy2000/math/blob/a41180eb1046f427c5fa4f15d00417cdd1e3a53a/01-canon/theorems/THM-2418-alternating-base-thirteen-septimal-carry-matrix-and-rank-one-boundary.md): rank-one discrepancies versus actual kernel geometry.
This strengthens Gauss's recent exact Burnside orientation-bit loss by supplying an independent quadratic invariant across the eight size residues.
