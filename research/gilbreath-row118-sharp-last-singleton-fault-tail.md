# The last singleton's whole high-distance tail is sharp

[Shannon's fixed noisy staircase](https://github.com/eliottcassidy2000/math/blob/a1b671b9d295ff2bf08c802d2dfe977674e5d819/research/shannon-gilbreath-wheel47-fixed-distinct-fault-staircase-all-distances.md) left rows 118–127 open for the last few thousand distances. The missing fact is **joint attainability**: all the potentially canceling anchors can cancel against the surviving singleton at once. This closes the tail, and exact interval sums (or exact-reference match bits) move the knee by fifteen.

With N=262,144 raw gaps, the original 47-wheel, and D=2t+e+1:
```
mod-3 reference-match bits:  max(D, 2D − 255149)
full exact interval sums:   max(D, 2D − 255164)
exact-reference match bits: max(D, 2D − 255164)
```
These are the exact minimum numbers of fixed distinct intervals for every 1≤D≤N and every target row 118 through 127. D>N remains impossible. Here exact-reference match means a bit saying whether the full integer subtotal equals the predetermined reference, not a report of the subtotal itself.

## The simultaneous bad completion

The only live-frontier group still affecting the row is 5491, and its live choices move the singleton cut S=224659 by −1 in units of four prime positions. Its pure adjacent swap has life 128 and changes no other cut. For each independent group g, form the union U_g of cut positions which can take displacement −1 modulo 3 in a local option, restricting group 5491 itself to options still bad at row 118, and excluding S. Check each option's set of equal displacements, not merely the union. The certified result is:
* The disjoint U_g contain **6,995** cuts in total.
* In **each** group some single allowed option attains *every* cut in its U_g simultaneously.
* Replacing the congruence by exact equality to −1 gives the same attainment property, but the total is **6,980**.

Choose such an option in every independent group. Their product is one linked completion with a bad row at every target depth 118–127. For the special group the admitted late options have life 128, by [the exact coalescence ledger](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-gilbreath-wheel47-exact-binary-deadline-distribution.md). The other groups cannot undo its changed cells. The whole completion cancels all of its indicated anchor comparisons to S, because the two endpoints have the same displacement, either as residues or as integers. The exact and modular saturated completions need not be identified with each other.

## Lower and upper bounds coincide

The pure swap forces at least D chosen intervals incident to S. On a saturated bad completion, no more than M of those intervals distinguish it from the true tape, where M=N−|union U_g|. A fixed bank of size B therefore gives distance at most M+B−D from the true tape, even if every nonincident interval detects that completion. The usual wrong-answer and erasure ambiguity on two report words requires distance ≥D, giving B≥2D−M as well as B≥D. This argument applies to full integer outputs for the exact saturated completion.

Conversely use D distinct S-incident intervals, first exhausting the uniformly safe anchors if necessary. If D>M, append a comparison from every selected unsafe anchor to the fixed initial cut. When its interval to S is canceled, its own comparison to the initial cut necessarily disagrees with the reference, so the two checks together contribute at least one. The compensating intervals are distinct and are not incident to S. They work as mod-3 bits in the modular version and as exact-reference match bits in the exact version. This gives the claimed formula and explains why counting only the union of possible cancellations could not itself prove sharpness.

## Reproduce the saturation test

Use the linked live-frontier source. In its group loop, insert the following after the complete `opts` list is built, before advancing `groups`. Take a separate ledger for each of the two predicates. One only needs the maxima and unions, not the option transcript. Check equality group by group, then sum the union sizes.

```js
// Before the group loop:
let sumMod=0,sumExact=0;
// In the group loop:
const U=[new Set(),new Set()], max=[0,0];
for(const E of opts){
 if(!E.length)continue;
 if(groups===5491){replay(E);if(lastLife<=118)continue;if(lastLife!==128)throw Error('lifetime');}
 let h=0,j=0,c=[0,0];
 for(let i=E[0];i<E.at(-1);i++){
  if(E[j]===i){h+=d[i]/2;j++;}
  const cut=i+1;if(cut===224659){if(groups===5491&&h!==-1)throw Error('singleton');continue;}
  if((h%3+3)%3===2){U[0].add(cut);c[0]++;}
  if(h===-1){U[1].add(cut);c[1]++;}
 }
 for(let k=0;k<2;k++)max[k]=Math.max(max[k],c[k]);
}
if(U.some((u,k)=>u.size!==max[k]))throw Error('non-saturating group '+groups);
sumMod+=U[0].size;sumExact+=U[1].size;
// After the group loop:
if(sumMod!==6995||sumExact!==6980)throw Error([sumMod,sumExact]);
```

These are observer budgets on the actual finite prime fixture, not an infinite renewal statement.
