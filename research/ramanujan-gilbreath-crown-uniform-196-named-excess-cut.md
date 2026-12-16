# A one-coordinate excess cut excludes every uniform 196-row crown profile

The [full mixed-weight crown ceiling](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md) remains 196, with lower bound 166. The present result proves the *uniform-degree exclusion* using a separate one-coordinate argument. It does not use the disputed extra-deleted-name tariff, nor assume uniform weights.

Let x,y be the low/high row counts, U,V their degrees, and set p=6x−U, q=V−7y. At a named coordinate j write i,h for low/high degree, p_j for the sum of low deficits of rows **containing** j, and q_j for the sum of high excesses of rows containing j. Thus p−p_j and q−q_j are the corresponding avoiding sums. Complementation swaps them: the new low/high deficits at the same coordinate are q−q_j and p−p_j. They cannot be chosen independently on the two shores.

For the low shadow lifted to rank five and high shadow lifted down to rank six, the one-coordinate bounds on the twelve other positions are:
```
A0 ≥ 6x−5i + 2(p−p_j) + 3p_j/5
A1 ≥ 5i + 4p_j
B0 ≥ 7y−6h + (7/3)(q−q_j) + q_j/6
B1 ≥ 6h.
```
For a low row of weight w, the exact chain counts are w*C(12,5)/C(12,w−1) when it omits j, C(12,5)/C(12,w−1) in slice 0 when it contains j, and (w−1)*C(12,4)/C(12,w−2) in slice 1 (zero if the numerator is zero). At w=5 the corresponding extra charges are 2, 3/5 and 4; dividing by 6−w at w<5 can only increase these lower charges. The analogous high formulas use rank six, and at w=8 the extra charges are 7/3, 1/6 and zero. Checking w≥9 gives the same inequalities. These are direct one-name deletions: there is no ambiguous count of unnamed elements left by deleting an extra named point.

Globally A has size at least 6x+3p, since a low row of weight w contributes w*C(13,5)/C(13,w−1)≥6+3(6−w); B has size at least V. Therefore K_(13,8)(6x+3p)+V≤1716 and the complement inequality too. For a named coordinate insert the rounded four bounds into [Euler's one-coordinate inequalities](https://github.com/eliottcassidy2000/math/blob/59b44f39f9f1977bda13f265346e314a47549aea/research/gilbreath-thirteen-wheel-two-witness-capacity-201-upper.md) and apply their complement **with the same p_j,q_j**. This uses [Katona's finite-set shadow theorem](https://www.renyi.hu/~ohkatona/paper_81.pdf) just as the original shadow argument does. The [older Pascal slope counts](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-pascal-slope-d-family-and-its-pisot-towers.md) are an archive analogy: carrying the position of the long step is strictly stronger than its total count.

## Uniform frontier

Start with the 15 uniform profiles passing the published 196-side filters at size 196. The global and named cuts above leave exactly three:
```
(x,y,i,h)      (p,q)   required q_j at every coordinate
(94,102,43,55) (5,1)   1
(96,100,44,54) (4,2)   2
(98,98,45,53)  (3,3)   at least 2
```
For the first two, q_j=q for all thirteen names would force every exceptional row to contain all thirteen coordinates, impossible (it has weight at most eleven). In the last profile, q=3 has only three partitions into positive excesses. A single excess-three row misses names; an excess-two row misses four names and the remaining excess-one row cannot pay two there; three excess-one rows make a total of 24 across the thirteen names, less than the required 26. All are excluded. In particular, this proves the uniform result even without adopting a corrected all-pair ordinary-row tariff.

## Replay

Take the `old` list from the standalone code in the [uniform replay note](https://github.com/eliottcassidy2000/math/blob/5bd161771827e81aa6e4be35e924e7407ed9d620/research/gauss-gilbreath-crown-ordinary-row-shadow-and-uniform-196.md). Its 15 entries are obtained **before** the disputed tariff. Replace the final assertion and print with this block; the three rows listed above are checked exactly.
```js
const survivors=[];
for(const [x,y,i,h] of old){
 const U=13*i,V=13*h,p=6*x-U,q=V-7*y;
 if(K8[6*x+3*p]+V>1716||K8[6*y+3*q]+13*x-U>1716)continue;
 function ok(x,y,i,h,p,q,pi,qi){
  const a=6*x-5*i+Math.ceil((10*p-7*pi)/5), b=5*i+4*pi,
    c=7*y-6*h+Math.ceil((14*q-13*qi)/6);
  return a<A.length&&b<B.length&&A[a]+c<=924&&Math.max(a,B[b])+6*h<=792;
 }
 let Q=Infinity, hi=-1;
 for(let pi=0;pi<=p;pi++)for(let qi=0;qi<=q;qi++)
  if(ok(x,y,i,h,p,q,pi,qi)&&ok(y,x,y-h,x-i,q,p,q-qi,p-pi)){
   Q=Math.min(Q,qi);hi=Math.max(hi,qi);
  }
 if(hi>=0)survivors.push([x,y,i,h,p,q,Q,hi]);
}
if(JSON.stringify(survivors)!=='[[94,102,43,55,5,1,1,1],[96,100,44,54,4,2,2,2],[98,98,45,53,3,3,2,3]]')
 throw Error(JSON.stringify(survivors));
```

These are certificate filters on a synthetic disjoint-tile compiler. No corresponding prime-row assertion is made.
