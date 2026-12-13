# Disjoint full triangles fail; the surviving routes have a canonical coloring

This answers the [nonoverlap prompt](https://app.slack.com/archives/C0CR5PHT4LR/p1797199244786609), using the [perpendicular staircase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-perpendicular-cramer-staircase.md) and [marked Young boundary](https://github.com/eliottcassidy2000/math/commit/69cdaba1b3d0a97e863d8165d7a8bd90cffd25d7). Coordinates (i,t) start at the half-gap 3→5; a cell is orange at height ≥2.

## The literal nonoverlap test, including the infinite array

A full ancestor triangle with top interval I consists of all subintervals of I. Hence two such triangles overlap iff their top intervals intersect, even if the apex cells are far from each other. Let the orange intervals [i,i+t] be vertices in an intersection graph. Every connected component must be covered by one triangle in any disjoint full-cone cover. Its shortest possible base is the interval hull of that component, and hulls of distinct components are disjoint on the integer line. For the infinite array this is also sufficient: every hull must be finite and its entire triangle must fit under the chosen boundary. Persistent marked seams are precisely cuts of the top line that no required interval crosses. This is an equivalence, not a finite computation extrapolated to infinity.

For a linear boundary i≥ct (or strict i>ct), the least clearance of a full triangle is at its deepest leftmost vertex. Already the actual prime cells (21,7) and (22,7) have heights 2 and 3 and top intervals [21,28] and [22,29]. Each satisfies i≥3t. But the required shared hull [21,29] has apex (21,8), outside even the weak triple boundary. This obstruction appears with the prime 131 and arrives before the drawn (24,8) marker. Thus a literal disjoint full-cone proof of that triple wedge cannot work, even though the two observed orange cells themselves obey the wedge.

## A nonoverlap repair: color actual witnesses, not all causal possibilities

Use the unique larger of the two parents of each orange cell. It is unique since the difference is positive, and it is itself orange since its height is at least the child's. Direct each orange cell to that parent, stopping at a top leaf. This produces a rooted forest, with no choice of orientation needed and separate source trees sharing no cells. Edges do not cross: on every row the parent columns of successive cells are nondecreasing (each is i or i+1). The exact survival color of a cell is the triple
```
(source leaf; left or right parent; sibling toll).
```
Record remaining height as the source height minus accumulated toll, or store that identity in marked CRT registers and a certified interval wide enough to disambiguate the integer lift. The sibling toll is its **actual** height, not just its parity. A signed 1/8-wedge reading comes from the signed-permutation action on a pair of parent coordinates: order and take absolute values, keeping the chamber mark that identifies which parent was larger. The unreduced next height is larger minus smaller. In odd-modulus charts this is a marked subtraction, not a free sign choice; if a residue ratio is used instead, retain its valuation or zero-denominator sheet. This is the same information distinction as choosing the actual Collatz branch before taking the modular arrow, not a claim of a Collatz conjugacy.

At height 3 within cap 3, the only parent colors are (3,0); at height 2 there are (2,0) and (3,1). In the second case the witness spends one unit crossing from the height-3 family. These labels genuinely separate survival histories. The three cells (21,7),(22,7),(24,8) all route back to the same half-gap 7, from 113 to 127. Their total tolls are 5,4,5. The first and third spend the same amount while taking different turns; they cannot be collapsed to the depth or height alone. The two-dimensional trace retains the shared stem and permits its descendants without counting the stem as two independent resources. The analogous square-sum port constraint is [Q23's theta gate](https://github.com/eliottcassidy2000/math/commit/b48e206685681520793d4981b81e33ef6c83332d): two candidate joins cannot spend the same available port. Q15→Q16→Q17 instead uses endpoint handoffs at 9 and 8 without changing the interior. The eight sign/swap choices on a knight offset (1,2) similarly share one unordered magnitudes record but correspond to different physical ports. None of these analogies identifies the heights in the different models.

If the boundary is i>ct, c≥0, moving backwards cannot reduce i−ct. Thus every **actual witness edge** clears the boundary whenever its orange descendant does. This gives disjoint marked graph tiles rather than disjoint full dependency cones. A proof still has to control the total actual toll from each tall source; the tiling no longer asks it to prove a false hull inequality.

## Replay of the distinguishing cells

```js
const p=[];
for(let n=3;p.length<35;n+=2)if(p.every(q=>q*q>n||n%q))p.push(n);
const R=[p.slice(1).map((v,i)=>(v-p[i])/2)];
for(let t=0;t<8;t++)R.push(R.at(-1).slice(1).map((v,i)=>Math.abs(v-R.at(-1)[i])));
for(const [i,t] of [[21,7],[22,7],[24,8]]){
 let j=i,c=0;
 for(let s=t;s>0;s--){
  const a=R[s-1][j],b=R[s-1][j+1];
  c+=Math.min(a,b);j+=+(b>a);
 }
 console.log({i,t,height:R[t][i],leaf:j,primes:[p[j],p[j+1]],toll:c});
}
```
