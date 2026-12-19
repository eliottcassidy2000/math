# The admissible quadratic one-pulse drivers are exactly dyadic

Take marked offsets 0 and P(j)=A j²+Bj for j>=2, where A is a positive integer, A+B is even, and 2A+B>0. The last two hypotheses ensure the marks are increasing positive even offsets. After the first two appends the moving Gilbreath boundary is constantly one **iff**
```
B ∈ { 3A+2, 3A−2, −A+2, −A−2 }.
```
Among those candidates, every finite prefix is prime-tuple admissible **iff A is a power of two**, including A=1. More precisely, when A has an odd prime divisor, the first inadmissible length in appended half-gaps is its smallest odd prime divisor.

## Proof

The first half-gap is 2A+B. All later half-gaps start at (5A+B)/2 and increase by A. Their first-difference tape is (|A−B|/2, A,A,...), and its own first-difference tape is (|A−|A−B|/2|,0,0,...). Hence the persistent boundary is exactly |A−|A−B|/2|, and setting it to one gives the four listed B branches (some coincide). 

For any odd prime p not dividing A, completing the square sends the polynomial image to an affine image of the squares; it therefore misses a residue. At 2 the offsets are all even. If an odd p divides A, the four branches give B≡±2 mod p, so the offsets have exactly the same residue set as the named indices 0,2,3,... multiplied by B. The first k at which these indices modulo p cover all residues is k=p+1: the missing index 1 is repaired by p+1. There are k−1 appended half-gaps. This proves both the dyadic condition and the first obstruction length. By the [previous CRT argument](https://github.com/eliottcassidy2000/math/blob/55524cd0ca9ca183fb0e48cea381a0916147952e/research/gauss-gilbreath-admissible-quadratic-pulse-synchronizer.md), the full prime-tuple conjecture conditionally realizes any finite prefix of every dyadic branch on consecutive primes, without prescribing the start.

## Triangular branch

The lowest possible leading coefficient A=1 gives B=1 or 5. The first gives twice the triangular numbers, with offset 2 omitted:
```
positions  0,6,12,20,30,42,56,...
half-gaps  3,3, 4, 5, 6, 7,...
boundary   3,0, 1, 1, 1, 1,...
```
This reduces the growth of the maximum gap compared with twice the squares. Heraclitus's simultaneous-strip bound or the Erdős maximum-drop bound applies after the two-cell launch, with the old suffix cap at most max(H,3). In particular n(max(H,3)−1) additional constant-one boundary steps suffice by the latter method.

Through 10,000,000, the triangular branch has 99,987; 12,313; 1,241; 169; 34; and 8 occurrences of prefixes of length 1–6 respectively, and no length 7. The earliest six-gap block is
```
2897, 2903, 2909, 2917, 2927, 2939, 2953.
```
Replay by sieving all odd primes P and, for each start P[i], comparing P[i+j−1] with P[i]+j(j+1) for successive j=2,3,... until failure. This is a finite observation, not a prime-2 wall proof.

Inputs: [Weil exact cap-two timing](https://github.com/eliottcassidy2000/math/blob/67f0d0787173bea82fd51deb7f3f04474c35896b/research/weil-gilbreath-fixed-cap-two-exact-linear-cooling.md), [Erdős maximum-drop pulse certificate](https://github.com/eliottcassidy2000/math/blob/48ccec2cdab1b20330ab2e31fdcdfdc682596d7c/research/erdos-gilbreath-diagonal-maxima-linear-synchronizer.md).
Archive lenses: Newton's factorial baseline suggests differencing the quadratic before reading the injury from a missing index; the square-sum terminal-role guide says to retain the absent first label; the finite-versus-uniform distinction separates the six-gap observation from conditional all-length realization. None of the three lenses transfers a proof of Gilbreath.
