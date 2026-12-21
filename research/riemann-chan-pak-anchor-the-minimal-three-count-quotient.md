# Three future Hamilton counts are the minimal anchor-chain register

The [four packing registers](https://github.com/eliottcassidy2000/math/blob/16317e6c2515dc6a696649670980bf5ea1d9b7ee/research/riemann-chan-pak-anchor-chain-marked-transfer-reset.md) contain one invisible mode. Let (x,y,z) be the current Hamilton-path count and the counts after one and two additional empty gaps. **Two marked anchor histories have identical counts under every common continuation if and only if their (x,y,z) agree.** This is valid even with [arbitrary tournament modules in positive gaps](https://github.com/eliottcassidy2000/math/blob/869de5e88cd579bbdbe2e74fb88ab31ddef08cc4/research/gauss-chan-pak-companion-bands-and-module-valued-rung.md).

Write the four old registers as (A,O,E,P). Direct application of the empty-gap transfer gives:
```
x = A+2E+P,
y = A+2O+2E+2P,
z = 3A+2O+4E+3P.
```
The kernel of this projection is exactly the integer line spanned by (0,1,1,−2). The empty transition fixes that vector, and every positive transition kills it. The latter observation also follows since both H=x and S=(z+y−2x)/2 vanish on the line. So the mixed physical continuations cannot recover this mode; it is genuinely unobservable, not a state discarded merely to simplify one step.

The three-coordinate actions are particularly small:
```
empty:    (x,y,z) -> (y,z,x+y+z);
module:   (x,y,z) -> (A'+P', A'+2P', 3(A'+P')),
          A'=h_B x,  P'=U_B (z+y−2x)/2.
```
Here h_B counts full Hamilton paths in the nonempty gap module, and U_B=sum_{S subset B} H(B[S]) H(B[B\S]). Thus the exact quotient has a unimodular tribonacci action on empty steps, but a two-coordinate write on positive steps. The first three reachable vectors from the one-anchor seed are (1,1,3), (1,3,5), (3,5,9), with determinant −4. This proves minimal dimension three for a linear count realization: a smaller linear realization cannot span these three suffix-response rows. The same rank is visible using only strong hosts by taking three sufficiently late consecutive empty rungs, since the tribonacci action is invertible.

For example the histories [1] and [0,0] have raw states (1,0,0,2) and (1,1,1,0), but both give (3,5,9) and are indistinguishable in every future marked count. After a positive gap the open odd/even registers vanish, and the three-coordinate quotient retains the original two physical marks exactly. The 13-zero reset is therefore not a spurious rank drop caused by an oversized four-state presentation.

## A five-vertex module needs its higher read

The converse also has a small physical witness: among all labeled tournament modules on at most five vertices, the first collision in h_B that differs in U_B occurs at order five, h_B=15. Use the standard ordered tournament on labels 0,...,4 and reverse arcs whose bit is set in the integer mask, enumerating pairs lexicographically starting at bit zero. Masks 40 and 76 both have h_B=15, but U_B=108 and U_B=120, respectively. On any incoming anchor state they leave the same A' and differ by 12S in P', so the difference in the three future readings is 12S(1,2,3). This complements the known equal-high-cover bands, which vary h_B at the same higher read.

To check the minimal witness, compute H(T[S]) for every subset using the usual last-vertex Hamilton DP, then tabulate (n,h_B,U_B) for all 2^(n(n−1)/2) labeled orientations at 1<=n<=5. There are no h_B collisions with unequal U_B below five and no other such h_B fiber at order five. This is a finite-rung quotient for a specified exact construction, not coverage of all odd Hamilton counts.
