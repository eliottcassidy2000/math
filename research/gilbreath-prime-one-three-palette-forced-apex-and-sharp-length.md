# The prime {1,3} palette has a forced cap and a forced apex transition

[Euler’s actual-prime seam](https://github.com/eliottcassidy2000/abstract-structures/blob/d11c8953ec2ea3c8c8681c1cb428bf5794a63fce/abstract-concepts/gilbreath-medium-gap-counts-do-not-fix-carry.md) shows that hot/cold order matters on the palette {1,3}, and its Pascal formula reads the exact integer apex. On actual consecutive primes above 5, however, two local obstructions **force** the apex once the word has at least four gaps:

| number of half-gaps, all in {1,3} | integer apex |
|---:|---:|
| 4 | 2 |
| 5, 6, or 7 | 0 |
| 8 or more | impossible |

The seven-gap bound is sharp on actual consecutive primes. This is an interior-triangle theorem, not a statement about Gilbreath’s leading wall.

## Modular constraints precede the Pascal read

Call half-gap 1 cold (full gap 2), and half-gap 3 hot (full gap 6). Modulo 3 a hot step holds the residue and a cold step moves it by −1. Two cold steps force a zero somewhere, since the residue would traverse all three classes. Thus there is at most one cold step. Modulo 5, four consecutive hot steps would make five primes in an arithmetic progression of step 6, a unit mod 5, again forcing a zero. Thus each hot run has length ≤3. Combining the two constraints, a word of length n≥4 has one cold site j with 0≤j≤3 and 0≤n−1−j≤3; in particular n≤7.

Mark hot sites by 1 and the cold site by 0. After the first difference, half of the integer entries follow adjacent XOR exactly, and at depth n−1 the apex is twice the XOR of the Pascal odd-index support. An all-hot word has apex zero in positive depth, so flipping its site j to cold toggles the apex iff j is a submask of n−1. At n=4 every j is a submask of 3. At n=5, j∈{1,2,3}, disjoint from support {0,4}; at n=6, j∈{2,3}, disjoint from {0,1,4,5}; at n=7, j=3, disjoint from {0,2,4,6}. This proves the table, not just a finite scan.

The seven-gap witness is
```
344231, 344237, 344243, 344249, 344251, 344257, 344263, 344269.
```
Its hot/cold word is 1110111. Trial division by primes ≤586 verifies every listed term is prime and every intervening integer composite. For example the following wholly integer replay checks the complete list:
```js
const isPrime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const a=Array.from({length:39},(_,i)=>344231+i).filter(isPrime);
if(String(a)!=='344231,344237,344243,344249,344251,344257,344263,344269')throw Error('witness');
```
At shorter lengths the distinction from Euler’s example remains: the two endpoint marks can matter at length three; at length four the modular restrictions force the output even though they do not prescribe the cold position. In all these words the alternating-match signs simply alternate, since both half-gaps are odd. Their sign excursions therefore have height at most one, regardless of whether the integer apex is 0 or 2.

Other archive mechanisms: the [gated upper bit at cap three](https://github.com/eliottcassidy2000/math/blob/17cb4a524552eea2e088214e314dee9bbff74474/research/gilbreath_cap_three_gated_second_color_and_sharp_dyadic_lifetime_20261214.md) distinguishes an ordered upper bit from the parity bit; the [signed Collatz/Pythagorean ladder](https://github.com/eliottcassidy2000/math/blob/0334258e97e47bd3c21cbca3dd9a3df990033fc6/research/three-rail-7-21-63-square-sum-quadratic-spacing.md) gives a separate example where a local residue constraint cuts down allowed geometric steps; the [K4,4 seam read](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) supplies the analogue of recovering a mixed invariant after projecting to simpler reads. Here the two local prime constraints happen to settle the entire higher-depth apex on one narrow palette.
