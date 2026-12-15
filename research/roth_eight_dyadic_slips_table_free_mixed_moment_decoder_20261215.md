# A table-free mixed-parity three-moment decoder for eight dyadic slips

This removes the finite table from [Kaczynski's exact eight-slip optimizer](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md). The result is about the same named linear, square, and cubic moments of the normalized slips. The released Roth terminal-space and global arithmetic claims are unchanged.

Let N≥6, and target moments Z,W,U be 2-adic integers. A mixed-parity N-tuple exists exactly if Z,W,U have the same parity and there is an integer 1≤o≤N−1 with
```
o ≡ W−2(Z−U) mod 8 .
```
For N=8, this is one mod-8 arithmetic test: the displayed residue cannot be zero. In particular the 7,168 residues modulo 32 in the previous certificate are precisely three quarters of the all-even triples, together with all the all-odd triples (equivalently 112 mod-8 triples, each with 64 lifts mod 32). For N≥9, all triples with the same parity have a mixed representation.

## 1. Choose the four occupancy numbers

For baseline digits r=0,1,2,3 let n_r count each, and let o=n_1+n_3. Squares give W≡o+4n_2 mod 8. Cubes give U≡o−2n_3 mod 4; subtracting from the linear row gives Z−U≡2n_2 mod 4. This proves necessity and tells us the parities required of n_2 and n_3. Set n_0=N−o−n_2 and n_1=o−n_3.

In addition, put K=2U−W. On digits 0,1,2,3 its contributions mod 16 are 0,1,12,13, respectively. Thus it asks for
```
K ≡ o + 12(n_2+n_3) mod 16 .
```
Its mod-8 part is automatic from the already specified two parities: the right side is congruent to 3o+2Z−4U, which differs from 2U−W by a multiple of 8. Changing either count by 2 toggles the remaining bit. We can do this and retain at least three occupied residues. If either parity class has size at least five, use two interior split counts of the required parity in that class differing by 2. If both parity classes have size at least three, fix an interior split in either and vary the other between two counts of the required parity. The only remaining case is sizes two and four: if the size-two count is odd it already splits and the other can vary; if even, vary it between 0 and 2 while splitting the size-four class. This covers every N≥6.

Let (Z₀,W₀,U₀) denote the actual moments of these baseline digits. All three targets
```
(Z−Z₀)/4,    (W−W₀)/8,    ((2U−W)−(2U₀−W₀))/16
```
are now integral.

## 2. A unit minor replaces the 32-adic seed table

Move a digit by r↦r+4b. In the three scaled rows above, its polynomial increments are
```
b,
r b + 2b²,
((3r²−r)/2) b + (6r−1)b² + 8b³ .
```
Modulo 2 as values, the last row has coefficient (3r²−r)/2+1 because b²=b; as a Jacobian row the coefficient is (3r²−r)/2. These differ by the first row, so both matrices have the same rank. For the four possible r, their last two Jacobian entries form the four distinct points of F₂². Any three occupied residue classes therefore give an invertible three-column minor. Select one digit of each of three occupied classes, leave all others fixed, solve the three scaled rows modulo 2, and Hensel lift. The minor remains a unit at every lift, since the scaled derivative matrix mod 2 is independent of b. Fixing Z,W,K fixes Z,W,U over Z₂. This constructs named integer seeds to any requested finite precision.

For a rectangular momentum request, simply test the possible mod-8 completions of the three targets using the displayed residue rule. Any completion passing lifts at all deeper precisions; if none passes, all entries must share a parity, and the original singular parity recursion applies unchanged. Full enumeration of a 32-adic state space is no longer part of the proof.

## Six is the sharp tape-length threshold

With five entries, take (Z,W,U)=(0,12,0), which passes the displayed mod-8 test with o=4. Its lone even digit has to be in class 0 mod 4. The mod-16 value K=2U−W forces the four odds to lie all in class 1 or all in class 3. In the first case the baseline moments are (4,4,4), and the required scaled triple has parity (1,1,1), contrary to the row relation s_K=s_Z+s_W for classes 0 and 1. In the second case the baseline moments are (12,36,108), and the scaled triple has parity (1,1,0), contrary to s_K=s_Z for classes 0 and 3. Hence there is no lift even mod 32. This makes six the first tape length at which the same-parity/mod-8 criterion suffices uniformly.

## Consequence and scope

The older counterexample tape with (Z,W,U)=(−4,−4,14) fails the indicated test: its would-be number of odd digits is 0 mod 8. This reproduces the obstruction to a mixed representation and explains why the parity recursion is required. A companion constructor checked 4,969 mixed triples on tape lengths 7 through 13 at eight bits of target precision. The [signed carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-three-integral-ledgers.md) and [word-aware reading bank](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) provide separate context: the three scaled rows are a genuinely joint read, and its unit determinant does not establish a common lifted object across primes.
