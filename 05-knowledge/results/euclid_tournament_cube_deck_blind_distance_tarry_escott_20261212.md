# Exact distances between deck-blind cube members via Tarry–Escott balances

Use the [indexed-invisible eight-module cube](https://github.com/eliottcassidy2000/math/commit/61827544e9b763eea308713a4b5cc96662dce1f2), on 8k+2 vertices. For k>=627 and each d=0,...,9, the minimum distance in the **full unlabelled arc-flip metagraph** between distinct members agreeing on every induced deck through size 8+d is exactly
\[
                             2(d+1).
\]
Each example below first separates one card size later. For d=9, this uses a correction for the pair statistic at size 17, not just an ideal moment balance.

## No relabeling shortcuts

Use [Hardy's degree-charge idea](https://github.com/eliottcassidy2000/math/commit/2e43bb3ce6dbf56eb04157ba020c548c9b101e58). The eight-vertex seeds have core score bands [4+8i,5+8i] and wrapper scores 1 and 8k. Every move between slots or wrappers changes score by at least three. For a vertex bijection, let m count relocated core vertices and t relocated wrappers. At least ceil(3(m+t)/2) disagreeing arcs are incident with relocated vertices, because each arc pays for at most two score-change units. At most m core slots are damaged. If the words differ in h slots, at least h−m additional internal arcs disagree in undamaged slots, since the seeds are nonisomorphic. Thus every slot-moving bijection has cost >= h+ceil((m+3t)/2)>h. A slot-preserving bijection attains exactly h by changing the one seed arc in each differing slot. This also proves geodesic convexity: a shortest path lifts to h labelled flips and an optimal endpoint bijection, so it stays in slots and uses one arc in each differing slot.

## Moment lower bound and sharp examples

Equal decks through 8+d imply equality of the first d positional power sums and the weight, by the crown read. Delete positions common to both words' B sets. The two residual sets have equal size h. If h<=d, their first h power sums determine their elementary symmetric polynomials and hence the sets themselves, by Newton's identities. Distinct words therefore differ in at least 2(d+1) slots.

For d<=8, the [ordinary moment classification](https://github.com/eliottcassidy2000/math/commit/61827544e9b763eea308713a4b5cc96662dce1f2) through size 16 shows that any ideal Prouhet–Tarry–Escott pair of degree d gives equality through 8+d at exactly this distance. Translate the integer sets into nonnegative slot indices; using the examples below, widths need not be minimal. They are standard small ideal balances, mostly from the table in [Borwein, Computational Excursions, p. 87](https://www.math.ucla.edu/~pak/hidden/Courses/Borwein-TEP.pdf#page=3). Their (d,k needed) values are (0,2),(1,5),(2,7),(3,12),(4,19),(5,27),(6,103),(7,51),(8,199). The next moment is necessarily distinct because the residual sets have size d+1.

For d=9 take the ideal symmetric sets
\[
 A=\{\pm99,\pm100,\pm188,\pm301,\pm313\},\qquad
 B=\{\pm71,\pm131,\pm180,\pm307,\pm308\}.
\]
Their pair-separation difference is -44. Insert the same six free positions 0,1,2,3,4,73 into both. Each of the first five adds 8 to the difference (at those positions the sum of distances from ±a is 2a in both sets), and 73 adds 4, because it crosses just the radius 71. Thus the pair statistic is now equal, all moments through degree 9 were already equal, and the Hamming distance is still 20. Translate by 313, fitting into k=627 slots. The first deck difference is at 18, detected by the degree-10 crown moment. This last correction is why a raw ideal moment pair alone need not attain the bound at size 17.

Numerical replay of all moment balances and the pair correction:
```js
const pairs=[[[0],[1]],[[-2,2],[-1,1]],[[-2,-1,3],[2,1,-3]],[[0,4,7,11],[1,2,9,10]],[[-8,-7,1,5,9],[8,7,-1,-5,-9]],[[-1,1,-11,11,-12,12],[-4,4,-9,9,-13,13]],[[-50,-38,-13,-7,24,33,51],[50,38,13,7,-24,-33,-51]],[[-5,5,-14,14,-23,23,-24,24],[-2,2,-16,16,-21,21,-25,25]],[[-98,-82,-58,-34,13,16,69,75,99],[98,82,58,34,-13,-16,-69,-75,-99]],[[-99,99,-100,100,-188,188,-301,301,-313,313],[-71,71,-131,131,-180,180,-307,307,-308,308]]];
const sum=(a,j)=>a.reduce((s,i)=>s+BigInt(i)**BigInt(j),0n);
const sep=a=>{let x=a.toSorted((a,b)=>a-b);return x.reduce((s,v,i)=>s+(2*i+1-x.length)*v,0)-(x.length*(x.length-1))/2;};
for(let d=0;d<pairs.length;d++){
 const [a,b]=pairs[d];
 if(a.length!==d+1||a.some(x=>b.includes(x)))throw Error("size");
 for(let j=0;j<=d;j++)if(sum(a,j)!==sum(b,j))throw Error("moment");
 if(sum(a,d+1)===sum(b,d+1))throw Error("next moment");
 if(d===9){const c=[0,1,2,3,4,73];if(sep([...a,...c])!==sep([...b,...c]))throw Error("pair");}
}
```
