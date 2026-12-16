# The bare Rule 30 two-wing tournament has an intrinsic center at every depth

For the [bare geometric two-wing fold](https://github.com/eliottcassidy2000/abstract-structures/blob/6250653b02ce380fb4d17bcec8d6e856e7f71472/abstract-concepts/rule30-two-wing-triangle-moment-and-rim-peeling-through-500.md), an intrinsic center test works for **every t≥4**, without knowing the preceding score multiset. In the unlabeled tournament, choose the unique vertex c that satisfies:

1. Both its in- and out-neighborhood have t vertices and are transitive.
2. The **second vertex** in the forward order of its out-neighborhood beats **every** vertex in its in-neighborhood.

Then c is the physical vertex 0. Sorting the two transitive neighborhoods recovers the signed labels. Thus the bare boards are rigid for all t≥4, and deleting the first in-neighbor and last out-neighbor gives the canonical predecessor at all these depths. This does not claim that the earlier *score-only* peeling test is unique at every time; it supplies a different, intrinsic geometric test.

## Four boundary identities do the work

Write B(a,b) for the cross bit from −a to +b, with 1 oriented left to right. For a≥b it is the bit at offset b from the left edge of row a, and for b≥a the bit at offset a from the right edge of row b. Denote those moving edge bits by L_t(k) and R_t(k). Their Rule 30 recursions, with nonexistent coordinates zero, are
```
L_t(k) = L_(t−1)(k−2) XOR (L_(t−1)(k−1) OR L_(t−1)(k)),
R_t(k) = R_(t−1)(k) XOR (R_(t−1)(k−1) OR R_(t−1)(k−2)).
```
Both edge-zero bits are always 1. The left columns L(1),L(2),L(4) are respectively 1 from t=1, 0 from t=1, and 1 from t=2. For the last assertion L₂(4)=1, and thereafter the zero in the offset-two column makes any 1 in offset four persist. The right columns R(1) and R(2) both equal t mod 2, since the edge-zero bit toggles each. Also R_6(3)=1 by six iterations. These imply:
- B(a,1)=1 and B(a,2)=0 for all a≥1;
- B(1,b)=B(2,b)=b mod 2 whenever b≥2, and both are 1 at b=1;
- B(a,4)=1 for a≥4, while B(1,4)=0;
- B(3,6)=1 and B(1,6)=0.

The physical 0 passes the test by its transitive wings and B(a,2)=0.

## Why no other vertex passes

For +1 the outdegree is t−1; for +2 it is 2t−2, so neither is balanced at t≥4. Take +r with r>2. Its in-neighborhood contains 0 and +2. If it also contains any negative vertex −a, then −a→0→+2→−a is a directed triangle there, using B(a,2)=0. Thus a candidate passing test 1 must beat every negative vertex. Its outdegree then equals t+(t−r); balance forces r=t. But its new out-neighborhood consists entirely of old negative vertices, all of which beat the old 0. To apply test 2, note that a negative vertex beating 0 is not itself a contradiction. Instead use the **old +2** in the new in-neighborhood: old +2 beats every old negative vertex. Hence the second new out-neighbor loses to old +2, and test 2 fails.

For −r with r≥4, its out-neighborhood contains −1, 0 and +4. They form −1→0→+4→−1 by the two bits at column 4. For −3 the same triangle with +6 works when t≥6. The scores of −1 and −2 are respectively 1+ceil(t/2) and 2+ceil(t/2), so neither is balanced at t≥6.

Only depths 4 and 5 need a finite check for the small negative labels. At depth four the only extra balanced vertex with two transitive neighborhoods is −2, whose out-order begins (−1,0); the second vertex 0 loses to −4 in its in-neighborhood. At depth five the extra candidates are −2 and −3. The first fails with the same old 0 against −5; the second has second out-neighbor −1, which loses to −5 in its in-neighborhood. This proves the unique intrinsic center for all depths.

To reconstruct, order each neighborhood from its unique first vertex to its unique last vertex. Their labels are (−t,…,−1) and (1,…,t). This uses only the orientation graph and t from its order. Induction on rows is not used for rigidity.

```js
const rows=[[1]];
for(let t=1;t<=6;t++){
 const p=rows.at(-1);
 rows.push(Array.from({length:2*t+1},(_,j)=>(p[j-2]||0)^((p[j-1]||0)|(p[j]||0))));
 if(t!==4&&t!==5)continue;
 const V=Array.from({length:2*t+1},(_,i)=>i-t);
 const A=(i,j)=>i>j?1-A(j,i):
   j<=0||i>=0?1:rows[Math.max(-i,j)][Math.max(-i,j)+i+j];
 const order=S=>{
  const d=new Map(S.map(i=>[i,S.reduce((s,j)=>s+(i!==j&&A(i,j)),0)]));
  return new Set(d.values()).size===S.length?S.slice().sort((a,b)=>d.get(b)-d.get(a)):null;
 };
 const candidates=V.filter(i=>{
  const H=V.filter(j=>i!==j&&A(i,j)),K=V.filter(j=>i!==j&&A(j,i));
  if(H.length!==t)return false;
  const L=order(K),R=order(H);
  return L&&R&&L.every(j=>A(R[1],j));
 });
 if(candidates.join()!=="0")throw Error([t,candidates]);
}
if(rows[6].at(-4)!==1)throw Error("right offset 3 at row 6");
```

This is an all-time identification theorem for the bare Rule 30 family. It does not prove score-multiset uniqueness, a universal tournament peeling theorem, or a prime conjecture.
