# Sharp mark budgets for mixed site and switch erasures

This extends [Hardy's sharp 58-mark example](https://github.com/eliottcassidy2000/math/blob/2a4d7751739ab959e8fee495e58cc506c0f3f548/research/hardy-prouhet-mixed-site-switch-erasure-congestion.md) and the [sharp early-anchor count](https://github.com/eliottcassidy2000/math/blob/3d3895346642e1fc365bd40c8fa897205d144bda/research/prouhet-mixed-slot-and-switch-erasure-anchor-law.md). Optimizing marks needs **two** occupancy histograms, not just the total one. In particular, it can pay to add several late stencils to avoid wasting expensive parity stencils at crowded early sites.

Each switch preserves moments 0 through k−1, k≥2. Allow e lost switches and f lost physical sites (each site removes every switch containing it). Peak physical occupancy is at most c, and the required literal gcd is (b−1)^k b^h with h≤H at all integer radices b≥2. Put D=H+1. A parity switch has P(−1)≠0.

For n markers in D early bins and l markers at distinct late bins, write R(n,l) for the number left after deleting the f busiest bins, when early occupancy is balanced. Explicitly,
```
t=floor(n/D); r=n mod D
R(n,l) = n+l − sum of the f largest entries of
           (r entries t+1, D−r entries t, l entries 1, zeros as needed).
```
For n early and l late switches, let a and u be the corresponding parity counts. The exact numerical feasibility conditions on these four counts (for the constructive classes below) are
```
0≤a≤n≤cD, 0≤u≤l,
R(n,0) ≥ e+1             (an early survivor),
R(n,l) ≥ e+2             (two survivors),
R(a,u) ≥ e+1             (a parity survivor).
```
Then minimize
```
2^k(a+u) + 2k(n+l−a−u).
```
This is the exact optimum whenever there is a 2k-mark step-product stencil. In particular it applies at k=2,3,4,5,6,8, by step lengths (1,2), (1,2,3), (1,2,3,5), (1,2,3,5,7), (1,2,3,4,5,7), and (1,2,3,5,7,8,11,13), respectively. The lower bound applies for all k; where the cheapest available small step product uses more than 2k marks, substituting its true cost gives an upper bound. In particular this lower bound does not automatically settle k=7 with mixed faults.

## Necessity

Any individual or site attack deleting all early starts makes the literal exponent too large, already at primes dividing the radix. An attack deleting all parity reports leaves divisor 3 at radix two, since P(2)≡P(−1) mod 3 and (2−1)^k=1. Any attack leaving exactly one survivor is also fatal: its start fixes h at the primes dividing each radix and its divided polynomial would therefore have to evaluate to ±1 at every b≥2. It would be constant ±1 and give the forbidden binomial stencil. An empty bank is not a solution.

Use first-site attacks only for the lower bound. Distributing the late starts singly can only improve resistance compared with grouped late starts, and balancing the early occupancies maximizes the survivors, since the sum of the f largest bins is minimized by balancing. Apply this once to all starts and separately to the subset of parity starts. This gives the three inequalities. The parity divisibility P(−1)≡0 mod 2^k forces at least 2^k marks in each nonzero parity switch. Matching moments and Newton's identities force at least 2k marks in every other switch.

## Construction attaining all three conditions simultaneously

Balance both the total and the parity early histograms. Place their heavy bins at the same end: when the floors differ, the smaller vector is below the larger regardless; when floors are equal, the smaller remainder is supported inside the larger. The parity-start vector is thus coordinatewise at most the start vector. Use distinct late starts for all l late switches, marking u of them as parity switches. All starts are placed before assigning any tails.

For each parity switch choose k private odd prime lengths, with the first beyond all starts and all previously placed tails, and each successive prime larger than their previous sum. Choose the prime families disjoint from each other and from the small stencil's fixed step primes. The parity supports have 2^k distinct unit marks, and all step lengths are odd, so P(−1)≠0. For each nonparity switch dilate the 2k-mark template by its own sufficiently large prime not in those families; the listed small products each have an even step, so their P(−1) is zero. This makes every non-start site private. Physical occupancies are therefore the prescribed starts and private tails. The same argument works for a more costly small product with an even step.

For any subset of templates, its largest f physical deletion groups cannot beat its largest f start groups plus available singleton groups. More explicitly, private tail erasures hitting a template from a start already hit add nothing; otherwise replace the private erasure by one at that template's start, which only enlarges the damage. The three inequalities ensure the existence of a lowest (early) surviving anchor, a surviving parity switch, and at least two survivors. Use the lowest anchor and the parity switch if distinct, otherwise use the lowest anchor and any other survivor. Their cross-family step lengths are coprime, so [the integral Bézout rule](https://github.com/eliottcassidy2000/math/blob/591ebeee8c7af331e4737723b0300a436ab4293d/research/prouhet-universal-erasure-bezout-before-radix-specialization.md) recovers exactly the common moment factor times the lowest radix power. Thus the construction even gives the symbolic ideal on each named survivor set.

## Concrete consequences

- With two lost sites, two lost switches and peak two, at quadratic moments the exact minimum drops from **58 to 46 marks** when H grows from 3 to 4. In the second case use five distinct early starts and one late start. Five parity switches, one small, suffice.
- With one lost site, five lost switches, peak three and H=2, at moments through degree four the exact minimum is **284 marks**. Nine early starts (three per bin) are unavoidable. The optimum has three early parity switches, one per bin, plus four late parity switches at distinct starts. The remaining six are small early switches. In contrast insisting on only one late switch forces nine parity switches and costs 298 marks. Parking four late full stencils, rather than duplicating parity inside a crowded early bin, is what makes the optimum.
- With two losses of each kind, peak two and H=3, at moments through degree seven the exact minimum is **1328 marks**. It becomes **1296** at H=4.

The finite optimization may cap its search at (cD+1)2^k whenever c(D−f)≥e+1 and D>f: fill every early bin with c full switches and park one full switch late. This satisfies all three inequalities. If that condition fails, no bank can preserve an early anchor. The examples below use this finite certificate. No prime-tuple cancellation is implied.

```js
function tail(f,D,n,l=0){return n+l-[...Array.from({length:D},(_,i)=>Math.floor(n/D)+(i<n%D?1:0)),...Array(l).fill(1)].sort((a,b)=>b-a).slice(0,f).reduce((a,b)=>a+b,0);}
function solve(e,f,H,c,k){const D=H+1,L=2**k,S=2*k;let best=Infinity,w=null;if(D<=f||c*(D-f)<e+1)return null;const budget=(c*D+1)*L;for(let n=0;n<=c*D;n++){if(tail(f,D,n)<e+1)continue;for(let l=0;S*(n+l)<=Math.min(best,budget);l++){if(tail(f,D,n,l)<e+2)continue;for(let a=0;a<=n;a++)for(let b=0;b<=l;b++){let x=a+b,cost=L*x+S*(n+l-x);if(cost>=best||tail(f,D,a,b)<e+1)continue;best=cost;w={n,l,a,b,cost};}}}return w;}
for(const [e,f,H,c,k,w] of [[2,2,3,2,3,58],[2,2,4,2,3,46],[5,1,2,3,5,284],[2,2,3,2,8,1328],[2,2,4,2,8,1296]])
 if(solve(e,f,H,c,k)?.cost!==w)throw Error("minimization");
```
