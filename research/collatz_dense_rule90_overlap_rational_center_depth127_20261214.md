# Dense Rule 90 overlap is governed by a rational Collatz center

Start from the [depth-27 all-baselines obstruction](https://github.com/eliottcassidy2000/math/blob/60336dadd905424cb2a77700feb363568768aa4f/research/collatz_overlapping_depth27_rule90_masks_no_common_endpoint_any_baseline_20261214.md) and the [27/127 Pascal conjugacy and common endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2f13166b1cb30169e163d92a79fb237efd579c96/cards/marked-ray-escape/collatz-pascal-conjugacy-and-single-board-odd-clock-test.md). At depth 127 the mask (1+z)^127 mod 2 is a run of 128 ones. Two translates at shift d have a right-only tail of d positions, a doubly flipped middle of length 128-d, and a left-only prefix of d positions. Unlike the gapped depth-27 stencil, the entire overlap can be tested at a single 3-adic center.

## Factoring out the exclusive tail

Fix a right-tail word and its complement. Let their odd counts be q_0,q_1 and the integer offsets be B_0,B_1 as in 2^d y=3^q X+B, now numbering the tail exponents from zero. In the middle overlap, the two words are some w and its complement. Both right-tail groups require **the same two words**, possibly in swapped order. If those middle words are separately compatible, their endpoint class is a single residue R mod 3^m where m is the larger odd count. Both tail inputs X_0,X_1 must belong to that class. Eliminating the common final endpoint y shows that the union of middle and tail is compatible exactly if
```
(3^q_1-3^q_0) R = B_0-B_1   mod 3^(m+min(q_0,q_1)).
```
Necessity follows by subtraction; sufficiency follows since the two congruences for 2^d y have nested moduli and this is precisely their consistency test. A large enough positive integer endpoint realizes the congruences on all four tracks.

If counts differ and the tail alone is compatible, the congruence says exactly that the middle words must be admissible backwards at the rational center
```
R_* = (B_L-B_H) / (3^q_H-3^q_L) in Z_3
```
where H is the larger count. Thus the middle can be tested on a pair of concrete rational states, both initially R_*. At each reverse step one must use 2x and the other (2x-1)/3, in either order; reject whenever the latter is not in Z_3. Equal states give just one branch up to interchange of the two complementary middle words. They can be represented by two integer numerators over the same constant denominator 3^(q_H-q_L)-1; this denominator is a unit mod 3. This is a center for the **overlap test**, not a common endpoint of the four positive integer starts. The left-only prefix remains to be tested if the center survives.

The numerator after removing 3^q_L is odd (exactly one tail word contains an odd branch at time zero). Consequently the reduced denominator has exactly v_2(3^(q_H-q_L)-1) binary factors of 2: one for odd count imbalance, and 2+v_2(q_H-q_L) for even imbalance. If q_0=q_1=q, there is no center: require m≤v_3(B_0-B_1)-q in addition to compatibility of the middle words. The numerator difference is odd and nonzero, so this is a finite cap.

Example: the right tail of length one gives R_*=-1/2, which is 1 mod3, so not even the first joint reverse step is possible. For length two the equal-count tails are incompatible, and the center for the remaining complementary pair is -5/8. It permits one reverse step, giving -5/4 and -3/4; neither allows the next odd inverse. Thus no dense overlap with two shared positions and shift two can work, irrespective of the earlier baseline.

## Exact finite result at depth 127

All shifts 1 through 51 fail before the left-only block, including every baseline on the masks. More strongly, across these shifts no dense overlap completes 27 middle steps. That excludes the same shifts at every all-ones Rule 90 depth with mask length at least d+27 (and applies to any dense pair of intervals, not just powers of two). Shift 52 also fails, with exact middle cutoff 29. This leaves shifts 53 through 127 unclassified.

The following replay tests precisely the exclusive tail and a prescribed number of overlap sites, using complete integer constants, not per-track residues truncated at their current odd counts. It fixes the last baseline bit to zero without loss: XORing the entire right mask just permutes the four tracks. The choice only removes symmetric work.
```js
const P=[1n], U=[1n];
for(let i=1;i<=90;i++){P.push(3n*P.at(-1));U.push(2n*U.at(-1));}
function prefix(d,L){
 const B=[0n,0n,0n,0n], q=[0,0,0,0];
 function f(i){
  if(i<0)return true;
  const z=i>=L?[0,0,1,1]:[0,1,1,0];
  for(let e=0;e<=(i===d+L-1?0:1);e++){
   for(let j=0;j<4;j++)if(e^z[j])B[j]+=P[q[j]++]*U[i];
   let k=q.indexOf(Math.max(...q));
   if(B.every((v,j)=>(v-B[k])%P[q[j]]===0n)&&f(i-1))return true;
   for(let j=0;j<4;j++)if(e^z[j])B[j]-=P[--q[j]]*U[i];
  }
  return false;
 }
 return f(d+L-1);
}
for(let d=1;d<=51;d++)if(prefix(d,27))throw Error("unexpected "+d);
if(prefix(52,29)||!prefix(52,28))throw Error("shift 52 cutoff");
if(!prefix(50,26)||!prefix(51,26))throw Error("sharp middle cutoff");
```
The modulus comparison is exact because earlier odd contributions cannot change a fixed low ternary digit. Dropping higher digits separately track-by-track is not exact: when a count increases, a previously discarded digit can become necessary. The block criterion avoids such premature truncation. This is a finite obstruction to realizing an entire Boolean comparison box at one integer endpoint, not a Collatz descent result and not a statement about Gilbreath's prime wall.
