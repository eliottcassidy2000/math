# Odd merges sharpen the Collatz near-critical prefix margin

A companion to the [public Principia sufficient-condition program](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md) and [the adverse parity-readout bound](https://github.com/eliottcassidy2000/math/blob/721f77b597adcfafbcc5e2adbaf2f7e91513a836/research/collatz-clock-readout-adversarial-prefix-errors.md). The connection to the signed common-exit work is that a nonrepeating trajectory cannot pay for two incoming odd branches to the same next odd state. The branches need not have equal halving budgets.

Use the shortcut T(x)=x/2 for even x and (3x+1)/2 for odd x; on odd inputs put F(x)=(3x+1)/2^v_2(3x+1). If x_0,...,x_N are distinct and m of x_0,...,x_{N-1} are odd, then, with an absolute constant,
```
log(x_N/x_0) <= m log 3 - N log 2 + (3/32) log(max(2,m)) + O(1).
```
In particular arbitrarily long prefixes with
```
m <= N log_3 2 - (3/(32 log 3)) log N - omega(1)
```
force repetition (eventual periodicity). This does not identify the cycle or establish that any orbit meets the inequality. The elementary distinct-odd estimate has 1/6 in place of 3/32; excluding multiples of 3 alone gives 1/9.

## Exact one-step packing

Every odd state after the first odd state is coprime to 3. With at most that first odd state and the last odd input omitted, all the remaining odd inputs are units modulo 3 and their F-images are distinct: each image is the next odd input in the given prefix.

All positive odd elements with the same F-image form a chain under x -> 4x+1. Indeed their numerators 3x+1 are powers of 2 times one odd integer, and the exponent parity is forced by congruence modulo 3. For odd x, a smaller positive odd immediate predecessor on this chain exists iff x=5 mod 8. On the 3-residues the reverse chain subtracts 1 at each step. Consequently, among odd x coprime to 3:
- if x=2 mod 3, x is not minimal among the unit branches exactly when x=5 mod 24;
- if x=1 mod 3, the first previous branch (if present) is a multiple of 3. The second previous branch is positive odd iff x=21 mod 32, giving x=85 mod 96 after intersecting x=1 mod 3. If that branch does not exist, no earlier odd branch exists.

These disjoint exceptions remove 5 residues from the 32 odd unit residues modulo 96. The 27 remaining classes are precisely the set of minimal unit branches. Replace each interior odd input by that minimum for its F-image, which only increases its reciprocal. As their images are distinct, so are these minima. The sum of the largest m reciprocals from this periodic set is (27/96) log(max(2,m))+O(1), by summing each class to the m-th element, which is (96/27)m+O(1). The two omissions cost at most 2. Now use the exact log product and log(1+1/(3x)) <= 1/(3x). For the nonrepetition test, m<=N, so the displayed prefix inequality would force x_N below 1.

The coefficient is sharp for the relaxation that merely chooses m positive odd units with distinct F-images: take the m smallest canonical branches. Their log corrections differ from one third of the reciprocal sum by a bounded amount, using the convergent sum of reciprocal squares. This is not sharpness on trajectories. A next question is whether simultaneous injectivity into several deeper F-images lowers the coefficient further, allowing O(j) boundary exceptions for F^j.

## Finite check

Independent replay for x<=19,999: iterate odd x coprime to 3 in increasing order, compute F by removing factors of 2 from 3x+1, and store the first x for each F(x). For all x the predicate for being first was exactly x%24!=5 && x%96!=85; 5,625 fibers appeared. The modular argument above is the proof.

## Two-step packing removes another 43/1024 of all integers

[Shannon](https://github.com/eliottcassidy2000/math/blob/921070423677c9778279745e799caab855c7b8e1/research/shannon-collatz-critical-prefix-one-inverse-fiber.md) and [Lagrange](https://github.com/eliottcassidy2000/math/blob/003fe3d69e505543ecd7cfeb35034dba5954413b/research/lagrange-principia-collatz-reciprocal-growth-sibling-sieve.md) independently obtained 3/32. The following improves it to **245/3072** at depth two, and to **727/9216** by adding Nemenyi's three-step class.

Let the first two valuations of x be a,b and put j=a+b, z=F²(x). For every pair i,J−i with 1<=i<J<=j, try
```
w = (2^J z - 3 - 2^i)/9.
```
When w is a positive integer coprime to 3, it is odd, (3w+1)/2^i=(2^(J-i)z−1)/3 is a positive odd integer, and its next iterate is z with exact second valuation J−i. Thus if w<x, x cannot be canonical for F². No assumptions on relative size of intermediate states.

For x>=L=27*4096, and j<=10, each test is constant on x mod L. The parity valuations stay fixed, z changes by a multiple of 27, and integrality and the unit condition depend only on the numerator mod 27. If J=j the height difference is constant; if J<j, w has slope at most 1/2 and at least 4/1024 as an affine function of x, with intercept of absolute value less than 120. Thus 0<w<x uniformly when J<j. If j>10 no test is needed. First remove noncanonical one-step branches: these cannot be canonical deeper either. The following independent pure-integer replay counts each remaining excluded class once.

```js
const L=27*4096, count=Array(11).fill(0);
let extra=0, overlap=0;
function odd(x) {
  let y=3*x+1, a=0;
  while(y%2===0) { y/=2; a++; }
  return [a,y];
}
for(let r=1;r<L;r+=2) {
  if(r%3===0 || r%24===5 || r%96===85) continue;
  const x=r+L, [a,y]=odd(x), [b,z]=odd(y), j=a+b;
  let hit=false;
  if(j<=10) outer: for(let J=2;J<=j;J++) for(let i=1;i<J;i++) {
    const n=2**J*z-3-2**i;
    if(n%9===0 && n%27!==0 && n>0 && n<9*x) {
      hit=true; count[j]++; break outer;
    }
  }
  if(r%384===307) { extra++; if(hit) overlap++; }
}
console.log(count.slice(4), extra, overlap);
// [1152,1152,864,720,432,216,108] 288 0
```

There are 31,104 one-step classes mod L. Delete the 4,644 two-step classes above. Thus the canonical F² representatives lie, up to finitely many small exceptions, in a periodic set of density 26,460/L=245/1024. A nonrepeating prefix has distinct F²-images among odd inputs except for the last two inputs that might lack recorded successors; the omitted states cost O(1) in the reciprocal sum. This proves 245/3072 for the correction coefficient.

For x=307 mod 384, x and x-2 are both odd units. Directly, x first takes valuations 1,3 and then reaches the pre-halving odd-step numerator (27x+31)/16 after its third odd operation; x-2 first takes 2,4 and its corresponding numerator is (27x+31)/64. Their odd parts coincide. These 288 classes do not overlap either deletion, as checked above. Passing to smallest three-step predecessors, deleting the 288 additional classes and allowing three boundary inputs gives correction coefficient 26,172/(3L)=727/9216, about 0.078885. These are rigorous bounds from finite residue screens, not claims of best possible coefficients under deeper packing.

## Growing lookahead removes the logarithmic correction altogether

Hardy's exact fixed-depth density computation suggests a different question: can we let the depth grow with the size cutoff, without needing sharp densities? Yes. There are absolute constants C and eta>0 such that **in every shortcut prefix with distinct states**, the number of odd inputs <= X is at most C X^(1-eta), uniformly in the seed and prefix length. In particular their total reciprocal sum is bounded by an absolute constant. No independence assumption about orbit bits is used.

Choose j=floor(log_2(X)/4), B=floor(5j/3), and discard the last j odd inputs, whose j-step odd successors might not be recorded. Their removal costs at most j in the count below X. Split the others by their total valuation through j odd steps.

**Low totals (<=B).** An odd start with a prescribed valuation word of total H is one residue class modulo 2^(H+1). This follows by iterating the affine shortcut parity branches: the word specifies all H shortcut input bits and specifies the following output bit to be odd. The shortcut bit prefix of length H+1 is in bijection with residues mod 2^(H+1), because shifting the starting seed by 2^i leaves its first i bits unchanged and toggles the next. Equivalently for uniformly chosen odd dyadic residues the valuation increments have probabilities 2^(-a), independently. This is a counting statement about seeds, not trajectories. Up to X the number of possible low-total starts is therefore at most
```
(X/2 + 2^B) P(A_1+...+A_j <= B) <= (X/2) theta^j + 2^B,
theta = (2/3)(5/4)^(5/3) < 1.
```
Indeed the low-total test is periodic mod 2^(B+1) and consists of 2^B times that probability many residue classes. Markov's inequality applied to (4/5)^(A_1+...+A_j), with E[(4/5)^A]=2/3, gives theta.

**High totals (>B).** For any x<=X with such a total H, its named j-th odd successor satisfies
```
F^j(x) <= (3^j / 2^(B+1)) X + (3/2)^j - 1.
```
The additive intercept obeys U_{i+1} <= (3/2)U_i+1/2 because every odd step has at least one halving. The retained inputs have distinct named j-th successors, so the right side also bounds their number. Here 3/2^(5/3)<1. The remaining terms j, 2^B and (3/2)^j are sublinear powers (or logarithmic). This proves the count, with for example eta=1/100 after adjusting C for small X; both theta and 3/2^(5/3) are <2^(-0.04) (these inequalities may be cubed and raised to the 25th power to compare integers).

Summing reciprocal contributions over dyadic bands gives an absolute bound, since the band at height 2^k contributes O(2^(-eta k)). Substitution into the log product now gives
```
log(x_N/x_0) <= m log 3 - N log 2 + O(1)
```
with a universal constant whenever there has been no repeat. Consequently, **arbitrarily long prefixes with m<=N log_3 2+O(1) force eventual periodicity**: without repetition these endpoints would all lie in a fixed finite set. In fact along a nonrepeating trajectory the excess m log 3 - N log 2 must tend to +infinity, since x_N tends to infinity. This proves neither that an arbitrary parity tape obeys the critical-count condition nor that only the trivial positive cycle exists.
