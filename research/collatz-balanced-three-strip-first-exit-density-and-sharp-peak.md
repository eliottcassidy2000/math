# First exit of the signed Collatz 3-strip has an exact binary distribution

Use the signed shortcut T_s: E(x)=x/2 on even x, O(x)=(3x+s)/2 on odd x, with s=±1. For each seed n, mark its own closed strip [n,3n]. Distinguish the first lower exit (a first strict descent *if it is the first strip exit*) from the first upper exit. This is not the first fresh join and does not count a later descent after an upper exit.

The [rotation construction for common-height first-crossing fibers](https://github.com/eliottcassidy2000/math/blob/cc9d904745888477b2fda4e643359dbff51e851d/research/collatz-first-crossing-fibers-rotation-sharp-convergent-bands.md) supplies the balanced word. The new observation is that when the ceiling is exactly 3n, its parity rule is forced. This gives the complete natural-density distribution of the marked first exit on both rails.

## A unique itinerary, and the exit types

At a strip height x<2n, an even step falls strictly below n, and an odd step stays in the strip. At x>=2n, an even step stays inside, and any odd x is at least 2n+1, so its odd step exceeds 3n on both signs. Thus there is exactly one safe letter at each height, including at 2n. Iterating this allowed-letter recipe without the parity guard yields a deterministic formal path for each seed.

For any fixed horizon t, at all sufficiently large n the formal path follows the same bare word w_1,...,w_t, where g_0=1 and
```
g_j = (3/2)g_(j−1) and w_j=O if g_(j−1)<2,
g_j = (1/2)g_(j−1) and w_j=E otherwise.
```
All g lie in [1,3), and g_j=3^(ceil(jα))/2^j with α=log_3 2. The branch is stable because no g_j equals 2: its distance is at least 2^(-j), and the signed affine carry has magnitude <=3j/2, since every intermediate ratio of two g values is less than 3. For instance n>3t·2^t suffices. A fixed parity word of t letters on either sign is realized on exactly one residue modulo 2^t: each next parity fixes one new bit, since the multiplier numerator is odd.

Therefore the natural density of seeds still in the strip after t steps is exactly 2^(-t), and the density exiting first at step j is 2^(-j). That exit is upper precisely when w_j=E (the actual step is the opposite of the required one), and lower when w_j=O. The infinite no-exit set has density zero by the strip-prefix bound; sending the finite horizon to infinity yields
```
upper-first density = Σ_(j:w_j=E) 2^(-j) = 0.14313725116205436...,
lower-first density = 1 minus this.
```
The tail after j terms is at most 2^(-j); both densities are the same on the two signs. The binary expansion is nonperiodic because the frequency of E is the irrational 1−α. Conditional on odd initial n, the upper-first density doubles (an even initial n exits below immediately).

## Sharp peak and the 9/8 rail

No ceiling strictly smaller than 3n can support arbitrarily long non-descending prefixes over arbitrarily large seeds. More precisely fix 1<H<=3 and t. The density of seeds staying in [n,Hn] for t steps is 2^(-t) if all g_1,...,g_t are <H on the plus rail, or <=H on the minus rail. Otherwise it is zero (indeed all sufficiently large seeds fail). This uses the forced itinerary above, the finite carry bound for strict inequalities, and the fact that every carry after the first O is strictly positive on plus and strictly negative on minus. At H<3 the first forbidden bare peak is controlled by the first positive rotation hit frac(jα)<1−log_3 H (use <= for the plus-rail equality case). The first record peaks are at j=1,2,5,8,27,46,65.

The density construction never needs three consecutive odd letters. At completed odd-run blocks the rising OOE has multiplier 9/8, while OE has multiplier 3/4. From a block-start multiplier x in [1,3/2), choose OOE if x<4/3, OE otherwise. This rotates log x by log(9/8) on a circle of circumference log(3/2). It is irrational, hence OOE stages approach the starting threshold 4/3 from below and their intermediate odd-odd peak 9x/4 approaches 3. That identifies why the 9/8 blocks, together with the cooling block, approach the optimal peak without ever needing a triple odd. It says nothing about continued descent or joins after the strip exit.

## Exact prefix replay

```js
let A=1n,B=1n,C=0n,D=1n,last=[0,1n,1n],records=[];
for(let j=1;j<=110;j++){
 const O=A<2n*B;
 if(O)A*=3n;
 B*=2n; C=2n*C+(O?0n:1n);D*=2n;
 if(A*last[2]>B*last[1]){last=[j,A,B];records.push(j);}
}
if(records.slice(0,7).join()!=="1,2,5,8,27,46,65")throw Error(records);
console.log(Number(C)/Number(D));
```
