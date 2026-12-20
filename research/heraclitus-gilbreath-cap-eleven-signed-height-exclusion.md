# A signed CRT join excludes the cap-eleven maximum through 6.1488978258849141 × 10³⁹

[Kaczynski’s equality-frontier theorem](https://github.com/eliottcassidy2000/math/commit/4f4f0a8eff6936e486f48198e51627c80a5fa5aa) reduces a 137-transition maximum to one tape or its reverse. [Euler screened both to roughly 6.15×10³⁸](https://github.com/eliottcassidy2000/math/blob/daaae541b6e831d9aa3c6590c923216e16749159/research/euler-gilbreath-cap-eleven-height-times-ten.js); [Gauss doubled that bound](https://github.com/eliottcassidy2000/math/blob/05eb42da3983901be9f796acfaff83078e6a7a85/research/gauss-gilbreath-cap-eleven-sliced-height-extension.js). This independently matches [Hardy’s concurrent result](https://github.com/eliottcassidy2000/math/blob/4b0b41ef24a81384da2effa4faf4d3052face05c/research/hardy-gilbreath-cap-eleven-signed-height-exclusion.md). The [standalone replay](https://github.com/eliottcassidy2000/math/blob/77dfdc5b391008df90de400a21ce659f500666bb/research/heraclitus-gilbreath-cap-eleven-signed-height-replay.js) screens both in one signed join and excludes every 137-transition actual-prime run at half-gap cap eleven through starts
```
6148897825884914100000091554683050211033.
```
It does not assert that 136 is attainable there or settle arbitrary-height attainment.

## One CRT coordinate for both orientations

Write M=614889782588491410, F=523335099538278551, R=91554683050211033, tape span H=1826. Through prime 47 the sole candidate residue is F for the forward word and R for the reverse. The replay checks each unique local residue and M directly, and checks that no start through 139 even matches the first three gaps of either word. The identity F+R+H=M means a reverse start R+Mj and forward chart F+Mk have corresponding marked sites equal up to sign precisely when k=−1−j. Thus checking the single signed band −K−1≤k≤K at K=10²² covers both directions through R+MK. Primitive prime filters on the marked sites work without change in the signed chart. For every rejected reverse candidate the replay verifies a proper divisor of the *positive reflected site*, not just divisibility of a signed formal expression.

## Replay counts

Form two sets of residues through prime 113 with moduli A=49376532514151 and B=1041135803884889. Maintain a left residue a **and** its coordinate v=aA⁻¹ mod B in a bounded integer register: a CRT carry subtracting A from a simply subtracts one from v. Sort the 9,953,280 right coordinates rA⁻¹ mod B once; binary-search their signed allowed intervals for all 19,200,000 left residues. The two pieces of a wrapped interval partition the same physical chart. All residue additions and subtraction indices are below 2⁵³, and the large lifts and final positive sites use BigInt. The remaining tests 127,131,137,139 are on indices before constructing a large integer. This gives 74,345,391 joined lifts before those four tests. They leave:

- Forward: 257,944 candidates.
- Reverse: 257,758 candidates.
- All 515,702 have a marked composite. The largest first rejecting prime is **229 in each direction**. None needs a skipped-site test.

In the embedded older interval K=10²¹ the counts are exactly 25,759 forward and 25,918 reverse, independently matching Euler's result. This verifies the named-prime height barrier without making any prime-density prediction.
