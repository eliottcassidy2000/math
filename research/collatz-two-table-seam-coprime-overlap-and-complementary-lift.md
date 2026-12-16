# Two multiplication-table rails for Collatz, with an exact overlap and return law

Use a common anchor n=0 (the one-cell table modulo 1) and two copies of the positive nodes n. The plus rail attaches modulus m=4n+1 to the outgoing arc at n; the minus rail attaches modulus m=4n−1. These labels use every odd m>1 exactly once across the two rails. The full step is n/2 when n is even and 3n+ε when n is odd, ε=+1 or −1. Both graphs have one outgoing arc at every node; zero has its own self-loop. We call the plus cycle 1→4→2→1 the standard cycle without assuming it is the only positive one.

## The actual cells

In the modulus-m table, keep row n. For even n use column (m+1)/2, the inverse of two: the entry is n/2. For odd n use column m−1, giving m−n=3n+ε. The target table label is (m+ε)/2 for an even step and 3m+2ε for an odd step. Thus the minus labels 3,7,11,15 give arrows 1→2,2→1,3→8,4→2. The standard plus cycle has outgoing labels 5,17,9; its adjacent labels on the other rail are 3,15,7. Keeping those two marks distinct permits both conventions without saying that an identical table generates both steps at once.

The shortcut T_ε takes one extra halving immediately after each odd step. In the same row its value is the residue of n·(-1)^n·(m+1)/2: odd n yields (m−n)/2, even n yields n/2. The new table label at an odd shortcut step is 3(m+ε)/2.

## Exactly where two tables overlap

For two tables of sizes M≤N, align indices in [0,M−1]. A cell (i,j) agrees in the two tables exactly when ij lies in one of the strips
```
[t·lcm(M,N), t·lcm(M,N)+M−1],  t=0,1,2,...
```
because its common residue must lie in [0,M−1]. In particular coprime sizes have only the unreduced strip ij<M. The two tables at the same seed n differ by 2 and are coprime. So are the successive table labels along **every full Collatz arrow**, since 2m'−m=ε on an even arrow and m'−3m=2ε on an odd arrow. This removes an ambiguity from the stitching proposal: there is plenty of honest common area, but no nontrivial ring quotient shared by the two tables at a full step.

At an odd shortcut step gcd(m,m')=gcd(m,3). When 3 divides m, the shortcut recovers exactly one additional possible wrapped strip, starting at L=m(m+ε)/2 and ending at L+m−1. No second wrapped strip is possible since 2L>(m−1)^2. The strip can be empty in very small cases. These are labeled equality regions checked in the actual cells, not identifications of two independent copies of all modular residues.

## The exact complementary lift across scales

Fix a nonzero parity word w of length k under the shortcut step, with s odd symbols at positions 0≤t_0<...<t_(s−1)<k, and put
```
C_w = sum_j 3^(s−1−j) 2^t_j.
```
The word determines one residue class on each rail modulo 2^k. This follows by induction: two candidates for the next bit differ by 2^k in the input and by the odd number 3^s in the current shortcut endpoint. Take the least positive representatives r_+,r_−. They sum to 2^k: sign conjugacy T_−(−x)=−T_+(x) over the signed integers gives opposite classes, and the zero residue is reserved for the all-even word. The two terminal heights in the positive rails satisfy
```
y_+ = (3^s r_+ + C_w)/2^k,
y_− = (3^s r_− − C_w)/2^k,
y_+ + y_− = 3^s.
```
Each height is positive; therefore they are the **complementary least positive nonzero residues mod 3^s**. For example, the odd-even word has k=2, r_+=1, r_−=3, and y_+=1,y_−=2.

This gives a reversible transfer between two scales for the marked words: for each next parity b, on each rail either keep r or add 2^k, according to whether the old endpoint parity already equals b. Their new endpoints are the shortcut step applied to y or y+3^s respectively. Exactly one rail shifts its representative if s≥1, since y_++y_− is odd. No independent representative may be chosen at the next stage.

For a fixed positive plus seed n and k with 2^k>n, its complementary minus witness is exactly 2^k−n. Non-descent of the plus seed through step k is equivalent to that witness ending at most 3^s−n at that step. This turns the proposed height comparison into a single named integral inequality, with the same witness at each scale as dictated above. It does not prove that this inequality must fail at some k for every n>1; the Marked Table construction by itself does not prove Collatz.
