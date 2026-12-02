# A protected +2 bridge that reaches every compatible residue

The [one-sided binary-tail construction](../off_apex_binary_tail_unit_bridge_20261202/README.md) gave one physical +2 arc with two protected moves, but only at lower heights 15 modulo 18. This note finds an eight-vertex core with coprime transfer coefficients and proves an **exact modular completeness criterion** for the entire cut architecture. It also gives an exact-height inverse inside the new family. These address different questions: matching an arbitrarily specified modulus does not guarantee matching an arbitrarily specified absolute integer. The [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) is not resolved.

## An eight-vertex core outside the old residue restriction

On the seven non-apex sites 0,…,6 use outgoing masks \((126,28,80,20,64,30,42)\). Exactly sites 0 and 5 beat the apex, so \(Q=33\). Reverse the physical arc on \(\{3,6\}\). From the cut formula in the earlier note the two signatures \((H_0,h(D),L,O)\) are
\[
 (37,23,71,47),\qquad (39,23,71,47).
\]
In each inner tournament there is one spanning path ending in Q. The replay computes those integers directly by endpoint subset DP, and independently counts paths and cycles on the padded boards.

As before put a transitive binary tail U before the seven core vertices, with each 1 denoting a comparison won by the apex. With \(F(U)\) the weighted inversion sum of its binary digits, the lower count is
\[
 P(U)=37+23F(U)+71U+23(U\bmod2);
\]
the same fixed arc takes it to \(P(U)+2\). The binary recurrence is \(F(2v+1)=F(v)\), \(F(2v)=F(v)+v+(v\bmod2)\).

For a protected cube use tails starting 10010 with at least six digits. Flip sites 1,4 (zero-indexed) as the first move and swap the bits at 2,3 as the second. Every cross distance between those two pairs is 1 or 2; their weighted inversion weights are both 2, so the swap's opposite changes cancel the mixed term. The first move increases U by at least 18 while losing at most 12 from F; the second increases U and F. Both moves preserve the last and first bits. They are disjoint from one another and the +2 arc, and independent in Hamiltonian gains. Each board has one spanning cycle by the cut path count. At U=36 the lower start is **3329**, its neighbor is **3331**, and the two gains are **1278 and 422**. Both older inverse families miss 3329: the off-apex family by residue, and the apex-row family by its four exact alternatives at k=20.

## A binary loop that changes the height residue without moving the tail residue

For any preserved cut signature write its lower height as \(H_0+hF(U)+LU+C(U\bmod2)\) with \(C=2O-L\). Here h and \(H_0\) are odd. Let \(M=2^a m\), m odd, and choose a positive r with \(r\ge a\), \(2^r\equiv1\bmod m\), and \(2^r\ge m\). After any required protected prefix, append r freely chosen digits to set U's residue modulo m. Append \(1^r\). The current tail is odd, \(U\equiv-1\bmod2^a\), and the added ones did not change either F or U modulo m.

Now repeat the block \(0^r1^r\). For an odd starting U, the zeros add \((2^r-1)U+1\) to F by the binary recurrence, and the ones add nothing further. The final U agrees with the starting U modulo M and remains odd. The increment \(\delta\) in F satisfies
\[
 \delta\equiv 2\pmod{2^a},\qquad \delta\equiv1\pmod m.
\]
This is a residue loop for U but a translation on F. For a desired even final tail append a single zero **after** all repetitions. This doubles U and adds \(U+1\) to F, only a fixed correction modulo M, independent of the repetition count.

### Exact classification of reachable residues

Let \(g=\gcd(h,L,m)\). Among odd heights, the attainable lower residues modulo M for a fixed final tail parity \(p\in\{0,1\}\) are **exactly**
\[
 H\equiv H_0+Cp\pmod g.
\]
Necessity is immediate. Conversely set the final residue of U modulo \(\gcd(h,m)\) so that \(H-H_0-Cp-LU\) vanishes there; this linear congruence is solvable precisely under the displayed condition. The initial free digits can set it, also when a final zero will double U, since the odd modulus makes 2 invertible. The remaining discrepancy is a multiple of the gcd of \(M\) with \(h\delta\): its odd part is handled by that congruence and its possible factor two by oddness of both heights. Solve the resulting one-variable linear congruence in the number of repetitions. Adding any period gives arbitrarily large U and hence arbitrarily large heights, without changing the prefix or final parity.

In particular this family hits every odd-compatible residue for every modulus iff \(\gcd(h,L)=1\). When the gcd has an odd prime divisor, the two final parities together give at most two residues at that prime. When it is one the construction succeeds for either final parity. For the new core \(\gcd(23,71)=1\). This supplies a literal +2 arc, two protected moves, and one spanning cycle in every congruence class of lower odd heights. For the old core \(h=9,L=27,C=9,H_0=15\), the same classification recovers the exact restriction \(H\equiv15\bmod18\).

## Absolute inverse within the new family

The loop can make the height much larger than the demanded residue, so it cannot be used as an exact selector by simply taking a large modulus. There is instead a separate exact family test. For given H≥37 take a power of two B≥max(2,\(\sqrt H\)) and split \(U=tB+b\). Read b as a fixed-width suffix; let r be its bit reversal and c the indicator that its first bit is zero. Define
\[
 a=71B+23(B-1-r),\qquad
 Y=H-37-23F(b)-71b-23(b\bmod2).
\]
Splitting inversions across the digit seam gives \(Y=at+23(F(t)+c(t\bmod2))\). Induction on the digits gives \(0\le F(t)+c(t\bmod2)\le t\). For Y≥0, the interval \([Y/(a+23),Y/a]\) has length less than one, so only \(t=\lfloor Y/a\rfloor\) needs testing. Check the equality and required prefix. This tries \(O(\sqrt H)\) suffixes with digit work per suffix, rejecting or returning actual physical contacts. The inverse is for this family, not all tournaments.

Replay: node replay.js verifies the core by subset DP, checks literal cube corners and spanning cycles, and independently tests the modular loop and inverse. The seed was found in a search, not asserted to be minimal or unique.
