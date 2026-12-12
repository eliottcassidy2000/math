# Sharp factor returns constrain the literal cube–fifth product read

**Proved.** Let a signed cyclic chart of length k have 3 and 5 as simple divisors. Suppose all nonzero normalized periodic correlations tend uniformly to zero and the actual [3] and [5] reads have losses tending to 1/4 and 3/10. Then the actual [15] read has asymptotic loss in **[3/8, 7/15]**, in the sense of liminf/limsup. On all but a vanishing proportion of 3×5 tiles, the two orders of taking majorities agree and equal the literal [15] mark. Nevertheless both orders can disagree with the flat majority: up to 3/4 of the tiles in the sharp local relaxation. Both endpoints are sharp in that local relaxation, not asserted attainable by coherent nested towers.

## Literal glue

Use CRT coordinates (x,i,j) in Z/(k/15) × Z/3 × Z/5. The [3] read is the mark at (3x,0,3j), the [5] read at (5x,5i,0); [15] is the central mark at (15x,0,0). A good tile has (a) all its column and row majorities equal to the corresponding actual reads, (b) those same equalities in the tiles at 3x and 5x, and (c) all row sums of magnitude 1 or 3.

To see that almost all tiles are good, use the single-prime moment identity and envelope from [Fermat](https://github.com/eliottcassidy2000/math/commit/a3ae63993c49568cb4e7ed970f141e119fb4c0ef): the sum over each prime's nonzero kernel autocorrelations is o(k), and each nonmajority fiber read adds at least one changed slot beyond its best-predictor loss. For [5], a row of magnitude 5 also loses a fixed positive amount in the envelope, because (5−1)(5−3)>0. Therefore each kind of local failure occupies o(k) fibers. Multiplication by 3 or 5 on the base is a permutation, so importing the failures from 3x and 5x still excludes only o(k) centers.

On a good tile, first take column majorities. They are exactly the five marks b(3x,0,3j) from the zero row of the tile at 3x, in permuted order. Its row majority is b(15x,0,0). First taking row majorities gives the same mark through the zero column at 5x. Thus order agreement, optional for arbitrary sign matrices, is *forced* for simultaneous sharp actual factor reads. It does not force agreement with the majority of all 15 entries.

## Product loss from a row certificate

Let B count rows whose absolute sum is 3. Write s for the total tile sum signed by the actual [15] mark. On a good tile, orient the three row sums by this mark. At least two are positive and all magnitudes are 1 or 3. Summing gives s in {−1,1,3,5,7,9}. At these values the maximum possible B is respectively 1,2,3,2,2,3, by adding three signed numbers from {−3,−1,1,3}. Consequently
```
12 s ≥ s² + 20 B − 33.
```
Bad tiles are negligible and all terms are bounded. The [5] kernel identity gives mean B=3/2+o(1), since summing the three squared row sums gives 3+8B on good tiles and has average 15+o(1). The full CRT kernel identity gives mean s²=15+o(1). Hence mean s≥1−o(1) and product loss (15−mean s)/30 is at most 7/15+o(1). The lower bound 3/8−o(1) is [Nemenyi's 15-fiber envelope](https://github.com/eliottcassidy2000/math/commit/4c2d25dc4f0166cb747cd831f4c022e0ae15f49b); directly, 8|s|≤s²+15 on the odd lattice. A bad flat-majority vote on a good tile requires s=−1 and B=1, so mean B≤3−2 Pr(s<0)+o(1), giving the 3/4 bound.

## Local extremizers and what remains

The three masks below, read row-major with bit 0 at the first entry and 1 meaning +, give the upper endpoint. Uniformly permute rows and columns independently and use a fair global sign, then take the common iterated majority as the product label. A counts monochromatic columns.

| Mask | Weight | A | B | s |
|---:|---:|---:|---:|---:|
| 1262 | 3/4 | 1 | 1 | −1 |
| 1071 | 1/12 | 2 | 3 | 3 |
| 1092 | 1/6 | 2 | 3 | 9 |

The law has mean (A,B,s²,s)=(5/4,3/2,15,1). Pairwise mean products vanish: by permutation symmetry they are constant in the same-row, same-column and disjoint classes; their individual sums are zero by the three squared-sum identities. Both orders agree on all three masks. The lower endpoint uses [the earlier three-tile mixture](https://app.slack.com/archives/C0CR5PHT4LR/p1797057440375129). By mixing the endpoints, all intermediate losses occur in this relaxation. The local models do not glue a whole tower: actual predictor signs on adjacent bases must still satisfy the same constraints there. [The independent boundary obstruction](https://github.com/eliottcassidy2000/math/commit/371294bed626e654a3a713f0ebbcd5341b8f8bc0) rules out one potential construction. This is a finite signed-matrix dictionary, not a new Fermat prime or an absolute shtuka construction.

## Three archive cues

- [Majority neighborhoods](https://github.com/eliottcassidy2000/math/commit/f4113b1b280aff34384a345b462e1f4e572acd45): use an exact linear inequality on a finite feature census; here the features are signed total, its square, and number of strong rows.
- [Two Pell clocks](https://github.com/eliottcassidy2000/math/commit/b8a7735ebde96685d22b9b6b9073acdd54df7e41): rectangular movement retains a full modular address. The mixed return here also retains the actual two coordinate addresses, rather than taking two independent fresh votes.
- [Precolored link extension](https://github.com/eliottcassidy2000/math/commit/c56d906146cad55fb84e4908176c25c178c2e3cb): eliminate interior states while preserving the specified boundary. Here the axis votes survive as prescribed marks on neighboring boards, not freely chosen labels.

## Exact replay (JavaScript)

```js
const sign=Math.sign, sum=a=>a.reduce((x,y)=>x+y,0);
function stats(m){
  const R=[0,0,0], C=[0,0,0,0,0];
  for(let i=0;i<3;i++) for(let j=0;j<5;j++){
    const z=2*((m>>(5*i+j))&1)-1; R[i]+=z; C[j]+=z;
  }
  return {a:C.filter(z=>Math.abs(z)===3).length,
          b:R.filter(z=>Math.abs(z)===3).length,
          s:sum(R)*sign(sum(R.map(sign))),
          agree:sign(sum(R.map(sign)))===sign(sum(C.map(sign))),
          good:R.every(z=>Math.abs(z)<=3)};
}
for(let m=0;m<(1<<15);m++){
  const {b,s,good}=stats(m);
  if(good && (12*s<s*s+20*b-33 || (s<0 && (s!==-1 || b!==1)))) throw Error(m);
}
const mix=[[1262,9],[1071,1],[1092,2]];
let A=0,B=0,T=0,S=0;
for(const [m,w] of mix){
  const {a,b,s,agree,good}=stats(m);
  if(!agree||!good) throw Error(m);
  A+=w*a; B+=w*b; T+=w*s*s; S+=w*s;
}
if(A!==15||B!==18||T!==180||S!==12)throw Error("moments");
return {boards:1<<15,A,B,T,S};
```
