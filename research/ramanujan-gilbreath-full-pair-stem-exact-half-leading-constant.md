# Exact leading stem cost for pure disjoint full-mask pair conflicts

**Result.** For J disjoint forbidden pairs with no other minimal obstructions, the optimal number P of gaps in a single common width-eight stem followed by full optional continuations is
`P = (1/2 + o(1)) J log J`.
There are no parallel background branches, and the upper construction keeps the original unscaled (50,10)^4 / 210^8 stem. Further, a prime with at least one occupied seam can witness three such pairs only at **17, 19, 23, 29**, and the three-pair multiplicative incidence pattern exists at all four. This last statement is about an arbitrary hole set, not a claim that the original short stem supports all four. This is synthetic wheel admissibility only.

The [previous Θ-bound](https://github.com/eliottcassidy2000/math/blob/e50099ebb9b289507c1c3a9fe0b80fa16844a495/research/gilbreath-disjoint-forbidden-groups-sharp-prefix-order.md) supplies the witness-prime method and the four-pair moment obstruction. The [original two-block census](https://github.com/eliottcassidy2000/math/blob/8fd2bfad121347e4daa7f5719c3483f06619f677/research/ramanujan-gilbreath-exact-background-free-disjoint-pair-capacities.md) distinguishes pairs from transversals. The old [difference-family session](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/difference_families_20261004.md) distinguishes addition of counts from composition across an actual shared endpoint; the latter is what cuts the stem cost here.

## Lower bound: finite arithmetic rigidity of the transversal cube

Translate the seam to zero; an optional full block with mark a visits a[1,8]. A pure family of three disjoint pairs needs **all eight** incidence words having exactly one 1 in each pair. Indeed each maximal choice containing one endpoint of each pair has a missing residue; it is covered by each of the three opposite endpoints because each complete pair fills the wheel. Hence every two endpoints from different pairs share at least two distinct wheel cells. The six marks are nonzero and distinct: zero is silent and a repeated mark across pairs would make a forbidden cross-pair. Within a pair equal marks cannot cause a forbidden union of two admissible singles.

Normalize the first mark to 1. Each of the four marks in the other two pairs is some i/j with i,j in [1,8], by a cross-pair intersection. The partner of 1 has a cross-pair intersection with one of those four and therefore is (i/j)(k/l). In the resulting table all coordinates have numerators at most 512 and denominators at most 64. An accidental modular equality between unequal coordinates is only possible at a prime dividing a nonzero integer of absolute value <32768. Consequently for every prime >32768 the complete equality table is rational. The finite replay below checks the rational table and every relevant smaller prime. All eight patterns occur only at 17,19,23,29. Given a table with those eight words, declaring exactly one address of each word to be a hole realizes the local complex. The seam is not any of those holes. Small primes below 11 cannot supply enough nonseam holes.

Assign each forbidden pair to a witnessing prime. The [general transversal bound](https://github.com/eliottcassidy2000/math/blob/a193b8f67dfdccb51d6cc3b7fa9f1b9caabe5f25/research/gilbreath-transversal-private-hole-product-bound.md) limits the small-prime exceptions by an absolute constant. Every witnessing prime is at most P+17, since the common stem contributes at most P+1 addresses and a pair contributes at most 16. Thus J≤2π(P+17)+O(1), giving the asserted lower bound by the prime number theorem.

## Upper bound: cover the wheel in one pass rather than doubling every tile

For every active prime p≥71, the two full pairs with marks (1,4) and (2,3) have actual rational witnesses 2,16,3,24. Their incidence words, ordered by the marks 1,4,2,3, are respectively 1010,0110,1001,0101. All are unchanged modulo p. Translate to the original seam at 1920 and multiply these four offsets and corresponding marks by a common nonzero λ. At most 64 scalars are excluded by collision of a protected point with the 16 original prefix addresses other than the seam, so choose λ avoiding them. We will arrange that exactly these four points remain unvisited by the longer stem.

A full block with mark a starts at x and reaches x+8a, visiting x+ja for 1≤j≤8. Any two safe addresses x,y can be joined by two full blocks avoiding the four holes: choose intermediate endpoint z, first mark (z−x)/8 and second mark (y−z)/8. Each of the 15 tested addresses other than fixed y is an affine function of z with nonzero coefficient, so at most 60 z are forbidden. Starting at the original seam, visit each of the at most four circular intervals of safe addresses. Bridge to its first point; then ordinary +1 blocks cover eight new cells at a time. Bridge to each of its at most seven leftover cells, and at the end bridge back to the original seam. The total is at most p/8+66 full blocks. All addresses outside the four holes have now been visited. No forward/reverse tile duplication is required.

Use the first ceil(J/2) primes ≥71. At each take its route, padded by zero marks to the maximum route length. Give the assigned four branches their local marks, and every other branch zero; for odd J put just one pair on the last wheel, still keeping the four holes. Choose each *physical* mark 10+40t by CRT, enforcing its prescribed residue at active primes and zero at other relevant primes, and taking t≡2 mod 3. The finitely many primes 2 and 5 already divide all physical marks. CRT lets successive marks be arbitrarily large in their own residue classes, so the original first hits and subsequent strict doubling conditions are retained. The stem returns to the original seam at each active prime. At all other primes up through the global address bound, appended blocks remain at that prime's original seam; the original stem misses a residue at every prime, checked through 17 below. Larger primes cannot fill for any subfamily. The maximal active prime is (1/2+o(1))J log J, and the number of actual stem gaps is that prime plus at most an absolute constant (as an upper bound). This proves the leading constant.

## Replay of local obstruction

Enumerate only the marks intersecting the first endpoint in at least two cells, and compare exact 6-bit supports. In the rational run all numbers are scaled by 840², a common denominator.

```js
const D=n=>Array.from({length:n},(_,i)=>i+1);
const units=D(8), L=705600;
function cube(p){
 const md=x=>p?x%p:x, scale=p?1:L;
 const S=new Map();
 function get(n){let a=S.get(n);if(!a){a=[...new Set(units.map(i=>md(n*i)))];S.set(n,a)}return a;}
 function reach(n){const r=new Set();for(let a of units)for(let b of units){let v=n*a;if(p){while(v%b)v+=p;}if(v%b===0)r.add(md(v/b));}return [...r];}
 // All b are units for the modular search. Rational n has denominators already cleared.
 const Ix=new Map();
 function cross(a,b){let i=Math.min(a,b),j=Math.max(a,b),k=i+','+j;let x=Ix.get(k);if(x===undefined){x=get(a).filter(v=>get(b).includes(v)).length>=2;Ix.set(k,x);}return x;}
 const T=reach(scale).filter(t=>t!==scale&&cross(t,scale)).sort((a,b)=>a-b);
 for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++){
  const a=T[i],b=T[j];
  const U=T.slice(i+1).filter(x=>x!==b&&cross(a,x)&&cross(b,x));
  if(U.length<2)continue;
  for(let k=0;k<U.length;k++)for(let l=k+1;l<U.length;l++){
   const c=U[k],d=U[l];
   for(let x of reach(a)){if([scale,a,b,c,d].includes(x)||![a,b,c,d].every(y=>cross(x,y)))continue;
    const marks=[scale,x,a,b,c,d], H=new Map();
    for(let q=0;q<6;q++)for(let v of get(marks[q]))H.set(v,(H.get(v)??0)|(1<<q));
    const patterns=new Set(H.values());
    if(D(8).every(n=>{let i=n-1;return patterns.has((1<<(i&1))|(1<<(2+(i>>1&1)))|(1<<(4+(i>>2&1))));}))return marks;
   }
  }
 }
 return null;
}
function primes(n){return D(n).filter(x=>{if(x<11)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;});}
if(cube(0)!==null)throw Error("rational survivor");
const got=primes(32768).filter(p=>cube(p)!==null);
if(got.join()!=="17,19,23,29")throw Error(got);
let x=0;const A=[0];for(let i=0;i<16;i++)A.push(x+=(i<8?(i%2?10:50):210));
for(let p of [2,3,5,7,11,13,17])if(new Set(A.map(a=>a%p)).size===p)throw Error(p);
```
