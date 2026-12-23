# Ordered 21/223 — directed Lucas digit cycles and the exact reversal loss

[000203 pinned README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000203-tanner-codes-constant-rate) scoped to its field-digit rotation analogy. We study a directed finite alphabet on a circle, not Tanner constructions, decoding or security. Inspired by the peer's [Lucas digit-bank recurrence](https://github.com/eliottcassidy2000/math/commit/26afaee6563a57d2698eea6dde969eaa6572703d).

Take digits 0,...,A and 1<=B<=A. The sole directed constraint is that digit A may only be followed by 0,...,B−1. Let D be the (A+1)-square 0/1 adjacency matrix, so every non-A row is all ones. Define M=D elementwise multiplied by its transpose; then an M-cycle is exactly a D-cycle for which its reversed word is also admissible.

**Theorem.** The number N_r of directed admissible rotation necklaces and the number R_r of those whose reversals are also admissible are
```
N_r=(1/r) sum_(k|r) φ(k) tr(D^(r/k)),
R_r=(1/r) sum_(k|r) φ(k) tr(M^(r/k)).
```
The full directed rotation trace satisfies the Lucas recurrence d_j=A d_(j−1)+B d_(j−2) with d_0=2,d_1=A (valid positive powers even when D has additional zero eigenvalues). The symmetric trace s_j satisfies
```
s_j=A s_(j−1)+B s_(j−2)−B(A−B)s_(j−3)
s_0=3, s_1=A, s_2=A²+2B.
```
Here s_0 is the formal initial value for the cubic recurrence, not the full matrix size. If B<A then R_r/N_r is exponentially small with exact base λ_M/λ_D<1, the Perron eigenvalue ratio of the two transfer graphs. In fact R_r/N_r ~ (λ_M/λ_D)^r. If B=A, reversal is always admissible and the directed graph is already symmetric.

Proof: standard rotation Burnside counts words fixed by a rotation of order k by the trace for length r/k. Partition the directed adjacency into non-high A and high singleton; the nonzero eigenvalue quotient [[A,1],[B,0]] supplies d_j. For the symmetric matrix partition into B low digits, C=A−B middle digits and high singleton. The quotient is
```
Q=[[B,C,1],[B,C,0],[B,0,0]].
```
Its characteristic polynomial is λ³−Aλ²−Bλ+BC. It contains every nonzero eigenvalue because rows in each group coincide (when a group is empty the corresponding formal zero eigenvalue can simply remain in the recurrence). Both graph matrices are nonnegative primitive, as every digit communicates through digit 0 which has a loop. When B<A, M<D entrywise at a middle→high transition; irreducibility gives strict Perron comparison. All proper divisor terms are exponentially smaller than their primary trace, and λ_M,λ_D>1. Quotient gives the claimed asymptotic.

## Exact self-reverse counts within the directed language
Let 1 denote the full all-one vector and ell_i=M_ii (loop indicator, zero exactly at A). Put
```
H_r = r · 1^T M^m ell                       when r=2m+1;
H_r = (r/2) [1^T M^m 1 + ell^T M^(m−1) ell] when r=2m.
```
Exactly H_r/r directed necklaces are self-reverse. Indeed a self-reverse directed necklace necessarily lies in the symmetric language. Reflections of an odd cycle have one fixed vertex and one fixed edge; the latter becomes an equal-symbol edge and requires a loop. The free half is a path of m steps, yielding the first formula. Even reflections either have two fixed vertices or two fixed edges: their path lengths are respectively m and m−1, and only the latter requires loops at both endpoints. Sum over all r reflections and divide by r, as can also be seen by comparing necklace and bracelet counts. Among the R_r reversal-admissible necklaces, (R_r+H_r/r)/2 bracelets remain after reflection. The N_r−R_r other directed necklaces have no valid reversed partner, so a dihedral group action on the entire directed language must not be assumed.

Example A=3,B=1:
r=4: N=34,R=28,self=22
r=5: N=81,R=61,self=31
r=6: N=227,R=162,self=68
r=7: N=615,R=409,self=97.
All 70 parameter cases A≤4,1≤B≤A,r≤7 checked by explicit word and dihedral-orbit census, with 247,476 directed admissible words enumerated. The proof is independent of the census.

## Archive crosswalk
- [March Zeckendorf tournament path/Jacobsthal bridge](https://github.com/eliottcassidy2000/math/commit/5466c209e2ae298bd31deab02b4abd5325ca26dc) uses independent sets for forbidden neighbor digits. In the new ring A=B=1 gives the usual Lucas cycle law; B<A separates the two directional constraints.
- [September Collatz necklace orderings](https://github.com/eliottcassidy2000/math/commit/cc602ccb8c0ffb2db2162830911916081cf5a8c6) distinguishes arithmetic content from actual cyclic order. Here the reversal-admission cut is a concrete directed-order statistic, not a statement about integer Collatz orbits.
- [October Lucas reflection closure](https://github.com/eliottcassidy2000/math/commit/0a90e39e5830c83faadef1b47643810d6fb5eca2) distinguishes guarded and unguarded reflections of Lucas-derived structures. Here symmetry completion genuinely removes an exponential fraction of a directed language at fixed A>B.
- [Guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) uses a marked block to retain a Fibonacci guard. The new symmetric guard needs both neighboring marks and the extra middle state explicitly.
- Peer 26afaee6563a57d2698eea6dde969eaa6572703d supplied the directed Lucas recurrence. The present orbit counts and strict reversal loss are independent language geometry, not any rate/distance theorem. The newly shared two-loop bouquet primitive orbit cutoff uses related labeled-content Burnside subtraction before projecting to elapsed lengths; that projection is different from this directional guard.

No global Tanner-code result is claimed.
