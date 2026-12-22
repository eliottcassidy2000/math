# A power-of-two exit is a negative control for the Collatz rival detector

Read-only inputs: [Principia's RDC-04](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/proof_skeletons.md#rdc-04--finite-universal-descent-cover-open), [Hardy's 19-bit hitting law](https://github.com/eliottcassidy2000/math/blob/e8cc79fd32139fbcbb073231a1fc51d951148ee7/research/hardy-principia-smaller-rival-cylinder-exact-hitting-law.md), and [the first-crossing clock for mixed three-bit blocks](https://github.com/eliottcassidy2000/math/blob/a5432d7868194da296aba46ea418e3a9cbc167ed/research/euclid-principia-collatz-three-block-first-crossing.md). No upstream change.

Write T(x)=x/2 for even x and (3x+1)/2 for odd x. Parity bits are read **before** each step.

## 1. No fixed-horizon descent cover, even on either named gate

A finite table prescribing one iterate per cylinder has a maximum iterate K. Every positive n=-1 mod 2^K has K initial odd steps, so T^j(n)+1=(3/2)^j(n+1)>n+1 for 1≤j≤K. Each of the gates n=2 mod 9 and n=20 mod 27 intersects this class in arbitrarily large n, by CRT. Bounded exceptions cannot help. Along the same prefix there is not even a smaller positive rival reaching T^j(n) in at most j steps: F(x)=(3x+1)/2 bounds every step, is strictly increasing, and its iterates increase on positive arguments; T^j(n)=F^j(n). This refutes RDC-04 with its literal fixed iterates, not a finite proof that permits a variable stopping time.

## 2. A permanent negative control, with an exact first-drop time

For any b≥1 and gate a mod 3^h, put R=(9/8)^b and choose a sufficiently large power of two P=2^e such that
```
2^e = 9^b(a+5) / 8^b - 5  (mod 3^(2b+h)).
n = 8^b(P+5)/9^b - 5.
```
Division by 8^b in the congruence is modular. The right-hand side is 1 mod 3, and 2 generates the units modulo every 3^j: its order mod 3 is 2 and v3(4^d−1)=1+v3(d). Exponents may therefore be taken arbitrarily large in one explicit progression. The congruence gives n in the requested gate and 8^b dividing n+5. For x=3 mod 8 the block is 110 and T³(x)+5=9(x+5)/8. The divisibility condition inducts through b blocks to exactly P. Each intermediate value exceeds the original n after time zero: inside each block the first two steps rise and even the landing is above the block start. Thereafter the orbit halves to 1 and alternates 1,2. Its entire parity tape is (110)^b 0^e (10)^∞, so it never sees 111, let alone Hardy's 19-bit detector. For example, 227 in the 2 mod 9 gate goes 227→341→512→256→128 and then halves to 1.

The number of halvings after reaching P until the first strict drop below n is eventually exactly q=ceil(b log₂(9/8)) on this exponent progression. Indeed P/n=R+5(R−1)/n>R>2^(q−1), and P/n<2^q whenever n>5(R−1)/(2^q−R). Here R is never an integral power of two. Thus the exact first-drop time is **3b+ceil(b log₂(9/8))** for all sufficiently large allowed exponents. Even a bounded number of completed odd/even run pairs cannot suffice for descent. This is stronger than long finite avoidance: these controls converge, have known first-drop times, and never hit the detector.

## 3. Prefix-to-exit compiler

The same construction works on any prescribed length-L shortcut parity prefix containing s≥1 odd bits. Its seed cylinder is n=n₀+2^L t and its endpoint is y₀+3^s t. The last odd step makes the endpoint a unit modulo 3, and halvings preserve that property. The gate n=a mod 3^h fixes t mod 3^h, say t₀; impose 2^e=y₀+3^s t₀ mod 3^(s+h). Now t=(2^e−y₀)/3^s gives arbitrarily large seeds whose exact controlled exit is a power of two. An all-even prefix can first be extended by one odd bit. This supplies convergent completions for every finite prefix and named gate, not arbitrary infinite continuations.

Checks: lifted the exponent modulo its exact order independently for both gates at b=1,…,64. Replayed exact integer trajectories, complete pre-cycle parity and first-drop time for b=1,…,4, for both gates. Rows are (b, exponent for 2 mod 9, exponent for 20 mod 27, first-drop time): (1,62,116,4), (2,158,1130,7), (3,1238,9986,10), (4,13388,52754,13).

**Scope.** The detector can still be part of a test for persistent ascent; what fails is universal occurrence, including among provably convergent seeds. A replacement target is a detector hit **or** a separately certified descent with no fixed time bound. The first-crossing marker has to survive the compression of a long ascent and its cooling tail.
