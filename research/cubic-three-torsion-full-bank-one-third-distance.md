# Using all unramified cubic types raises the bank distance to one third

The [split-only bank](./cubic-three-torsion-split-bank-hamming-law.md) makes a read only at completely split cubic primes p≡1 mod 3. In fact **all** auxiliary primes p∤6f can be used: the local coordinate is nontrivial precisely when the cubic algebra is unramified and the sign of its Frobenius permutation equals p mod 3 (with 2 interpreted as −1). The averaged nonzero-read parameter becomes p/[3(p+1)], three times the split-only value.

Fix the conductor f, signature and prescribed local types as in [Bhargava, §§4–6](https://hexagonmath.org/pdf/2612.03646v1), and put c0=Avg(|B(C)|−1). At auxiliary p the group U_p is the norm-one local unit cube-class group. Since p≠3, cubing is bijective on principal units, so this group is computed in the residue field:
- For the split quadratic algebra, it is the kernel of multiplication on two copies of F_p^× modulo cubes. Its order is 3 when p≡1 mod 3 and 1 otherwise.
- For the unramified quadratic field it is the kernel of the residue norm from F_{p²}^× modulo cubes to F_p^× modulo cubes. The source has order 3. The norm sends a generator to a generator, so the kernel has order 1 when p≡1 mod 3 and 3 otherwise.
- For the ramified quadratic field the norm induces a square on the common residue field, hence its kernel on cube classes is trivial.

Among unramified cubic algebras the identity and the 3-cycle types have split quadratic resolvent and total mass 1/6+1/3=1/2; the transposition type has nonsplit quadratic resolvent and mass 1/2. The partially ramified type has ramified quadratic resolvent. The denominator for the family excluding total ramification is 1+1/p. Thus the active probability is p/[2(p+1)] for either congruence class. In particular the unramified cubic *field* at p≡1, and the partially split unramified algebra at p≡2, are legitimate active types.

Condition on the local activity mask. Theorem 6 with the entire U_p or the zero subgroup gives uniform zero/nonzero readings in the averaged nonidentity class count, just as in the split-only proof. For every fixed auxiliary bank the exact generating function is therefore
```
Avg_C Σ_(b≠1) z^wt(b) = c0 ∏_p (1−θ_p+θ_p z),
θ_p = p/[3(p+1)].
```
No oriented refinement is needed. Failure of injectivity or a minimum distance ≤s has upper limiting field proportion at most (c0/2) times the corresponding Poisson-binomial lower tail, since each bad nonidentity element occurs with its distinct inverse. For any relative distance below 1/3 and all bank primes sufficiently large, this is exponentially small in the bank size, **taking the discriminant limit first for each fixed bank**. The result is an averaged distance statement, not a growing-modulus error term or a new class-group mean.
