# Exact 81 for integer-height wires on the cyclic nine-label tensor

In characteristic three, the cyclic nine-label tensor is, after a basis change, the coefficient-of-t⁸ form of three factors in F3[t]/(t⁹). Here is the sharp answer in one explicit *restricted* model for that form, related to [the one-leg coordinate restriction](cauchy-modular-elliptic-wire-one-leg-monomial-obstruction.md) and [the unrestricted 64–81 bracket](hadamard-nine-point-modular-wire-rank-one-span.md).

The three wires are finite sets A,B,C of distinct integer heights. The local readings of a triangle (x,y,z) are i=y−x, j=z−y, k=8+x−z. Ignore readings outside 0,…,8. Each valid triple of degrees i+j+k=8 must have at least one witness (exact output may use weights, or count witnesses modulo three). Thus the lower bound below does not assume unique witnesses. In this model the minimum product |A||B||C| is **81**, attained without weights or multiplicity. It is not an unrestricted linear-network lower bound.

## Construction and reduction

Take A={0,1,2}, B={2,5,8}, C={2,3,…,10}. For any i=0,…,8, precisely one pair (x,y) has y−x=i. For any j≤8−i its z=y+j obeys 2≤z≤8+x≤10. This gives exactly one witness.

To check the lower bound, permute wire sizes into order a≤b≤c. Cycling (A,B,C) to (B,C,A+8) cycles the readings; reversing to (−C,−B,−A) swaps the first two. So sorting loses no cases. By the earlier general linear bounds, any smaller cyclic candidate has dimensions (4,4,4),(3,4,6),(3,5,5), or (4,4,5), since (3,4,5) and (2,6,6) are already excluded. Alternatively the simple pair count below directly excludes those last two shapes.

For fixed i there are 9−i possible j, and each A-to-B pair of displacement i can cover at most c of them. Consequently there must be at least ceil((9−i)/c) such pairs. For (4,4,4), summing over i gives 15 necessary nonnegative pairs; there must also be three zero pairs, forcing at least three negative pairs amongst these three common heights. There are only 16 total pairs. For (3,4,6) and (2,6,6) the sum is all 12 pairs, yet two zero pairs force a negative one. For (3,4,5) the sum is already 13>12.

## Final finite check

For (3,5,5) and (4,4,5) there are at least 13 A-to-B pairs with displacement in [0,8]. For (3,5,5), the extreme A rows together contribute at least 8 of these pairs; for (4,4,5) at least 5. In each case that exceeds |B|, so some B height lies in both rows and the span of A is at most eight. Translate min A to zero. A minimal solution uses every label. Any used B or C label lies in [0,max A+8] since both are between x and x+8 on every allowed witness. Exhausting this now proved complete box leaves seven (A,B) candidates for (3,5,5), out of which zero pass the other two pair bounds. At (4,4,5) there are 30 pairs and two triples passing pair bounds, but neither covers all degree triples.

```js
function combinations(n,k) {
  const ans=[];
  function rec(j,s) {
    if (s.length===k) { ans.push(s); return; }
    for (let i=j;i<=n-k+s.length;i++) rec(i+1,[...s,i]);
  }
  rec(0,[]); return ans;
}
const count=(U,V,i)=>U.filter(x=>V.includes(x+i)).length;
for(const [a,b,c] of [[3,5,5],[4,4,5]]) {
  let pairs=0, triples=0, covers=0;
  for(const set of combinations(8,a-1)) {
    const A=[0,...set.map(x=>x+1)], n=A.at(-1)+9;
    for(const B of combinations(n,b)) {
      const P=Array.from({length:9},(_,i)=>B.filter(y=>A.includes(y-i)));
      if(P.some((p,i)=>p.length*c<9-i)) continue;
      pairs++;
      for(const C of combinations(n,c)) {
        if(P.some((_,i)=>count(B,C,i)*a<9-i || count(A,C,i)*b<i+1)) continue;
        triples++;
        const good=P.every((Y,i)=>Array.from({length:9-i},(_,j)=>j)
                         .every(j=>Y.some(y=>C.includes(y+j))));
        if(good) covers++;
      }
    }
  }
  console.log(a,b,c,pairs,triples,covers);
}
```
