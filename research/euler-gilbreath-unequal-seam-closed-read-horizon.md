# Unequal block lengths have an exact closed-form seam readout horizon

The [nonuniform seam test](https://github.com/eliottcassidy2000/math/blob/3f9f1c49d3c5adaf4489ef552b1c28e9136fa3de/research/gauss-gilbreath-nondyadic-block-seam-readout-horizon.md) tests an isolated seam against the actual left and right neighbor distances L and R. The test simplifies to one closed bit formula, with no missing intermediate depth.

Put A=L−1 and B=R−1. Let q be the highest power of two present in the bitwise intersection A AND B, or zero if that intersection is empty. Let

    T = (A OR B) OR max(0,q−1).

The exact isolated readout horizon is **1+T**: every depth from 1 to 1+T admits a one-seam cell carrying the original magnitude, and no larger depth can do so at an interior seam. For example (L,R)=(6,10) gives horizon 14, while (6,12) gives horizon 16. The relevant quantities are the available distances from the seam or tape ends in the cited isolated-window test.

## Proof

At depth t the two one-seam offsets must be x+y=t−1 with 0≤x≤A, 0≤y≤B, and x AND y=0. The last condition means the Pascal coefficient is odd by Lucas's rule. Denote the set of such sums by S(A,B). Split at the highest bit h of max(A,B). If both budgets have bit h, assign the high bit of the target to one side and all the lower bits to the other side; every target below 2h works, and no higher target is possible. If just one budget has the high bit, say A, every target below h fits in A alone. High targets must allocate h to x, leaving exactly the smaller problem with budgets A−h and B. The all-zero budgets give just 0. This induction proves S(A,B)=[0,T], and constructs a read location for each depth. In the equal case L=R this recovers the next dyadic width.

This is an integer absolute-difference certificate, not merely parity recovery: an isolated support starts from one pulse of height H, and all intermediate values are 0 or H until a second seam enters the cone. No assumption of prime adjacency or uniform spacing is used, and the result does not guarantee that the actual prime tape contains such a block. A stronger multicell decoder after the horizon is not excluded.

Exact check over all 8,100 pairs with 0≤A,B<90:
```js
for(let A=0;A<90;A++)for(let B=0;B<90;B++){
 let z=A&B,q=z?2**Math.floor(Math.log2(z)):0,T=(A|B)|Math.max(0,q-1);
 let sums=new Set();
 for(let x=0;x<=A;x++)for(let y=0;y<=B;y++)if(!(x&y))sums.add(x+y);
 if(sums.size!==T+1||Math.max(...sums)!==T)throw Error([A,B,T]);
}
```
