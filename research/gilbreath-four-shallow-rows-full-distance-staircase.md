# Four shallow Pascal rows: complete distance staircase and exact minimum support count

Completes [Euler's four-row plateau](https://github.com/eliottcassidy2000/math/blob/e7b95fc96787e4d94b418e0db8e79c6501e7a822/research/euler-gilbreath-four-row-cyclic-distance-plateau.md) and [Hadamard's h=8 exception](https://github.com/eliottcassidy2000/math/blob/2071e722725247c956fdcd5240e18d2c5b825e8c/research/hadamard-gilbreath-four-row-eight-phase-distance-exception.md), extending the [three-row full lane theorem](https://github.com/eliottcassidy2000/math/blob/f4bd0dcd898cfe79a65a053b3363cde02ef690ca/research/gilbreath-three-shallow-rows-all-lane-distance-law.md).

Let h≥8 even, L≥h−1 and read all physical cells at relative depths 0,1,2,3 on an even phase fibre. Put L=h−1+kh+j with 0≤j<h. Define a_j=4,6,8,9,10,10,... and n_j=2 for j≤3, n_j=h−j for j≥4. Then
```
d_h(L)=10k+a_j                      (h≥10)
d_8(L)=min(10k+a_j,L)               (h=8).
```
For h≥10 the minimum difference support count is n_j. For h=8 it is n_j if the first expression is strictly smaller than L, 1 if strictly larger, and n_j+1 if equal. A whole-phase flip is the extra support in the equality case. Below L=h−1 no bank of these rows can recover the even-phase word (two invisible phases).

This gives every shoulder step and its multiplicity, not just the plateau. In particular L=h−1,h,h+1,h+2 have distances 4,6,8,9. For h≥8 the first full four-row lane for two lies has length h; for four lies, length h+2 already suffices. On the actual length15, h=8 fibre the exact distance is14, with precisely two hard differences.

## 1. Full cyclic contribution

Let W_3 be the sum of the first three periodic report weights; it has minimum8, on phase pairs of cyclic distance1 or2 (and the whole support when h=8). A cyclic four-consecutive-symbol XOR gives weight2 on an adjacent pair, 4 on a distance-two pair and at least2 on any pair, since h≥8. Thus W_4≥10 on phase pairs with equality on adjacent ones. Proper even support of size≥4 already has W_3≥10 by the squared-cycle cut proof. If W_3=10 there, the fourth report cannot vanish identically: zero fourth row forces period dividing gcd(4,h) and zero parity on each four-window. For h≡2 mod4, the nonconstant alternating period-two word has odd total weight; for h divisible by4 and h≥12, a nonconstant such word has weight≥h/2≥6 and proper graph cut≥6. For h=8 the period-four words of weight4 have at least six graph cut edges (in fact each cut repeats), so W_3≥10; an equality here would not affect the base minimum supports below, which are uniquely adjacent pairs. Therefore for the recursion it suffices that every non-whole even support has W_4≥10 and each desired adjacent pair has W_4=10. The whole support has W_4=h.

## 2. Four initial shoulder steps

Recall the three-row minimum proof.

* L=h−1: the visible path-square endpoint singleton with the missing phase has three-row weight3. Exactly one four-window contains that endpoint, giving4. Any other visible singleton has weight≥4 and lies in a four-window; visible pairs cost at least5, and larger visible support costs≥5 except possibly a visible triple, whose path-square cut has at least2 edges and thus also costs at least5. A full visible support costs h−1≥7. So the two old minimizing pairs are the only minimum supports.
* L=h: the three-row endpoint adjacent pairs have weight5. Exactly one legal four-window crosses either pair oddly, giving6. The only three-row weight6 alternatives are the pair joining the two path endpoints and the distance-two pair at each endpoint; all have nonzero four-row read. To see that no larger proper support costs6, the path-square cut of a set with both shores≥2 has at least3 edges: if the path cut is one, the contiguous cut has three; if it is two and the distance-two cut vanishes the support alternates, which has h−1≥7 path crossings; otherwise at least one distance-two edge is added. Thus only two minimizers remain.
* L=h+1: the three-row weight7 pairs are {1,2},{1,3},{h−1,h−2},{h−1,h−3}. The two adjacent ones have exactly one fourth-row hit (the missing cyclic start h−2 or h−1 removes one of their two hits); the distance-two pair has at least two remaining hits. A three-row weight8 pair cannot have zero remaining fourth-row hits: an adjacent pair has two cyclic hits separated by four, so the two adjacent omitted starts cannot erase both, and every nonadjacent pair has at least four cyclic hits. Larger proper support costs≥9. Exactly the two adjacent pairs attain8.
* L=h+2: three full periodic rows are already present; their minimum is8, attained only by pairs of cyclic distance≤2 inside the unused suffix. The fourth row lacks only the last cyclic start h−1. An adjacent pair with first endpoint i has its two cyclic fourth-row hits at starts i−3 and i+1. Exactly the adjacent pairs i=2 and i=h−2 lose one, hence give9. Every other pair either already has greater three-row cost plus at least one fourth hit, or has ≥2 fourth hits. Larger support costs at least10. Hence exactly two minimizers.

## 3. Plateau and repeated periods

At L=h+t, 3≤t≤h−2, all four report types have full cyclic copies. Extra reads have supports contained within the prefix 0,...,t−1, while every phase in that prefix has its extra singleton. An adjacent pair wholly within the unused suffix contributes10 and no extra. There are h−t−1=h−j such pairs. A distance-two pair has W_4=12, and a nonadjacent pair at greater distance has W_3≥10 and positive fourth weight. A larger proper even support of weight≥4 has W_3≥10; equality would imply a proper cut of size6 with four support vertices (or six vertices with a cut of four, impossible unless its complement is singleton, excluded by even parity). If it also has zero fourth read then it is period4 as above. In h=8 the zero-fourth period-four proper support has weight4 and the squared-cycle cut is ≥8, not6 (each period-four two-one block contributes at least4 per repeat); in h≥10 the earlier paragraph eliminates equality. Thus exactly the adjacent pairs attain10, with no whole-phase tie because L>10 for h≥8.

Increasing L by h adds one full periodic bank, weight W_4≥10 on every non-whole support. All the named minimizing pairs have W_4=10, so their same minimizer set and counts recur, with distance increasing by exactly10. The whole support is separate, always weighing L; for h≥10 it cannot catch the adjacent pairs, and at h=8 the minimum and tie formula above follows. This is an exact all-lane four-row law, capturing the competing global even mode.

## Replay
```js
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
for(let h of [8,10,12,14,16])for(let L=h-1;L<=2*h+2;L++){
 let masks=[];for(let s=0;s<=3;s++)for(let i=0;i+s<L;i++){let m=0;for(let j=0;j<=s;j++)if((j&s)===j)m^=1<<((i+j)%h);masks.push(m)}
 let min=Infinity,count=0;
 for(let x=1;x<1<<h;x++)if(!(pc(x)&1)){
  let v=masks.reduce((a,m)=>a+(pc(x&m)&1),0);
  if(v<min){min=v;count=1}else if(v===min)count++;
 }
 let z=L-h+1,k=Math.floor(z/h),j=z%h;
 let a=[4,6,8,9][j]??10,d=10*k+a,n=j<4?2:h-j;
 if(h===8){if(L<d){d=L;n=1}else if(L===d)n++}
 if(min!==d||count!==n)throw Error([h,L,min,count,d,n]);
}
```

Connections: the old cyclic Moore graph is replaced by its square plus a four-vertex hyperedge; the marked Ferrers prefix produces an actual linear staircase multiplicity; the 8-period whole-phase flip is the hidden diagonal degree of freedom (an exact K4/two-tiling analogue). The result concerns the full parity measurement menu, not an optimal sparse query budget or prime-height theorem.
