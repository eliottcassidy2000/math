# A certified 33-deletion staircase at the equal-ratio 3617 wheel

Use the original eight-lane wheel, restoring site 0 only for reference bookkeeping, as in the [one/two/three-deletion census](https://github.com/eliottcassidy2000/math/blob/41e3ca8907883fb9d4597d5311cad5e973e4738f/research/gilbreath-3617-exact-one-two-three-deletion-repairs.md). Delete the **specified** sites R_k={6,12,…,6k} mod 452 from the reference cover, and forbid their reentry. Then:

- For 1≤k≤33 the exact foreign repair cost is **2k+1**.
- For 34≤k≤109 the cost is between 2k and 2k+1.
- For 110≤k≤225 it is between 2k−1 and 2k+1.

These bounds concern one named deletion progression, not all deletion sets of the same size. At four deletions this gives an exact nine-tile repair of {6,12,18,24}. The 33rd deletion needs 67 foreign tiles. This is a synthetic fixed-ratio wheel, not a prime-gap statement.

## Primal staircase

Use the original zero-based foreign color types. For every x∈R_k take (5,x) and (1,x+9), and add (6,6k+254); all coordinates are modulo 452. Types 5 and 1 cover, at x, lanes {0,1,2,4} and {3,6}, respectively. The type-5 tile for the next site covers lane 5 at x, and the type-1 tile for the preceding site covers lane 7 at x. The prefix covers lane 7 at the first site 6. The last additional tile covers lane 5 at 6k because its displacement there is 198 and 254+198=452. The progression has period 226, so k≤225 never deletes zero and all selected tiles are distinct.

## Dual contacts

A collection of still-missing, pairwise non-co-coverable contacts lower-bounds the number of foreign tiles. Take lanes 0 and 6 at every deleted site. Up through k=109 no such contact touches the prefix. Two contacts in the same lane are disjoint automatically; across lanes 0 and 6 the only even displacement difference among the seven types is 250. Solving 6t=250 mod 452 gives t=117 mod 226, with least absolute representative −109. Thus the cross-lane pair cannot interact for k≤109. For k≤33 adjoin the contact in lane 5 at the last site. For either base lane j∈{0,6}, solving 6t=S[i][5]−S[i][j] mod 452 in all seven types gives no t from 0 to 32; the first nonnegative t is 33. This gives 2k+1 pairwise separated contacts.

For the last range, take lanes 0 and 7. Every lane-7 displacement is odd, so no tile can hit both a lane-0 and a lane-7 contact at even addresses. The prefix covers exactly one such contact, at the first site. This supplies 2k−1 independent contacts.

## Replay

Use the arrays S,F and modular function from the linked census:

```js
for(let k=1;k<226;k++){
 const R=Array.from({length:k},(_,i)=>mod(6*(i+1)));
 const U=R.flatMap(x=>[[5,x],[1,mod(x+9)]]);
 U.push([6,mod(6*k+254)]);
 const hit=Array.from({length:8},()=>new Set);
 for(const [i,x] of U)for(let j=0;j<8;j++)hit[j].add(mod(x+S[i][j]));
 for(const x of R)for(let j=0;j<8;j++)
   if(!hit[j].has(x)&&!F[j].includes(x))throw Error("upper "+k);
 const J=k<=109?6:7;
 const L=R.flatMap(x=>[[0,x],[J,x]]).filter(([j,x])=>!F[j].includes(x));
 if(k<=33)L.push([5,R.at(-1)]);
 if(L.length!==2*k+(k<=33?1:k<=109?0:-1))throw Error("count "+k);
 for(const row of S){
   const marks=new Set;
   for(const [j,x] of L){
     const z=mod(x-row[j]);if(marks.has(z))throw Error("dual "+k);marks.add(z);
   }
 }
}
```

Compare the [private-hole atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/77c46a3d641e0acd26827393e66552bf9d7cf24c/abstract-concepts/cyclic-wheel-span-and-private-holes.md): this dual retains named contacts (OR coverage), not merely the rank of the address bank. The [Ferrers atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/e3fa749b88bbfe710eafd5b8d631ebcc8db8d575/concepts/marked-integral-lattice/ferrers-rectangle-extremal-newton-denominator.md) suggests pinning the last slot, while the [Petersen seam card](https://github.com/eliottcassidy2000/abstract-structures/blob/c6283a8b5d1bd48d004a11cd99aa3d37d7994995/concepts/petersen-seam-observation/README.md) suggests explicitly testing when two named requests share a physical tile.
