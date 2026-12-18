# Integral convex crossings: Petersen and its two Kuratowski reductions

Shiva Kintali's [Every Planar Graph has an Integral Drawing](https://hexagonmath.org/2612.03660v1) claims a crossing-free straight-line grid drawing with integral edge lengths for planar graphs. Its [source](https://hexagonmath.org/api/v1/works/2612.03660v1/source?path=Harborth.tex) uses paid pentagonal rims in triangulated disks, with angular and collinearity conditions. This note is not a review of the full proof. It isolates a separate result applicable to the archive's three nonplanar controls: **requiring all vertices, crossings, and split-edge lengths to be integral costs no crossings in any prescribed circular order**.

## The integral circular chart

For positive rational t put
     
    p(t) = ((1−6t²+t⁴)/(1+t²)², 4t(1−t²)/(1+t²)²).

Its angular coordinate is 4 arctan t and increases strictly around the circle. The chord p(s)p(t) has rational length 4|s−t|(1+st)/((1+s²)(1+t²)); this follows from the sine half-angle formula. Hence each desired order has a complete rational-distance drawing. Four endpoints alternate exactly when the two chords cross. During construction, a prospective third concurrent chord with the new endpoint can hit an old crossing point only in one choice on the circle for each old endpoint and pair of old edges. Avoiding this finite list gives distinct two-edge crossings. In fact use disjoint ordered integer parameter blocks of size n^5+1, giving t=O(n^6), since there are fewer than n^5 forbidden values at each step.

Every proper crossing is the rational intersection of two nonparallel rational lines. Each subsegment has rational length, either by its rational line parameter times the rational full chord length or by direct calculation. Dilate by one integer clearing the coordinate denominators of all vertices and all crossings. A rational distance whose square is now an integer is itself an integer. Thus both the original drawing and its planarization have integral coordinates and lengths, and the required opposite segments at each inserted crossing remain collinear. The width and height are at most exp(O(n^4 log n)), since each crossing has O(log n)-bit coordinates and there are O(n^4) points. This bound is not a claim of efficient minimum scale.

The circular chart yields a crossing-free drawing exactly for circular orders with no alternating neighboring edges (globally, the outerplanar graphs). This is why it cannot replace the disk argument on arbitrary planar graphs. Conversely the existence of an integral drawing of an abstract planarization, by itself, does not ensure the opposite halves form straight lines when the crossing labels are suppressed.

## Two exits from Petersen preserve different data

In the named model with two five-rims on i and i+5 (rim steps 1 and 2 respectively), contracting the five spokes gives every edge of K₅ once. Deleting vertex 0 and suppressing its three resulting degree-two neighbors 1,4,5 gives K₃,₃ with shores {2,8,9} and {3,6,7}; the three new edges are 2–6, 8–7, 9–3. These are the same three graphs in the archived [Bass cut–cycle comparison](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/05-knowledge/results/bass_cut_cycle_ramanujan_klein.out). Their reductions preserve abstract graph structure, not the line directions that decide this length problem. Even the two consecutive displacement vectors (3,4),(4,3) have length 5 each and a chord of length 7√2: suppressing a bent path is not the inverse of splitting a straight edge. A marked crossing on a paid line, by contrast, is exactly reversible.

The counts below concern strictly convex orders and count crossing *pairs*. The circle construction realizes all of these with distinct crossing points, also on the integral grid.

| Graph | minimum convex crossing pairs | labeled cyclic orders achieving it, up to reversal | total such orders examined |
|---|---:|---:|---:|
| K₅ | 5 | 12 | 12 |
| K₃,₃ | 3 | 6 | 60 |
| Petersen | 9 | 120 | 181,440 |

The Petersen witness in the named model is 0,1,2,3,4,7,9,6,8,5. The 120 minimizers count orders, not graphs up to automorphisms. These are not unrestricted crossing numbers. For example, for K₅, use four rational-distance circle points surrounding the center and the center itself, avoiding diameters. This gives an integral drawing with only three crossings: the four outer points give one convex quadruple, and the center lies inside exactly two of the four outer triples, leaving two other convex quadruples. The certificate on the circle therefore measures a geometric regime, not the nonplanar graph alone.

## Exact replay

Fix label 0 first to quotient rotations and use p[1]<p[n−1] to quotient reversal. For each pair of edges with four distinct endpoints the alternation test is XOR of the two endpoints' inside/outside bits relative to the first chord.

```js

function census(n,E){
 let best=Infinity, number=0, one=null, count=0, dist={},mark=[];
 for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)if(new Set([...E[i],...E[j]]).size===4)mark.push([...E[i],...E[j]]);
 const p=[0],at=[0];
 function go(mask){
  if(p.length===n){if(p[1]>p[n-1])return;
   let c=0;for(const [u,v,x,y] of mark){let a=Math.min(at[u],at[v]),b=Math.max(at[u],at[v]);if((a<at[x]&&at[x]<b)!==(a<at[y]&&at[y]<b))c++;}
   count++;dist[c]=(dist[c]??0)+1;
   if(c<best){best=c;number=0;one=p.slice()}if(c===best)number++;return
  }
  for(let v=1;v<n;v++)if(!(mask&(1<<v))){at[v]=p.length;p.push(v);go(mask|(1<<v));p.pop()}
 }
 go(1);
 return {best,number,one,count,dist};
}
const K5=Array.from({length:5},(_,i)=>Array.from({length:5-i-1},(_,j)=>[i,i+1+j])).flat();
const K33=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>[i,j+3])).flat();
const P=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[i+5,(i+2)%5+5],[i,i+5]]).flat();
console.log([census(5,K5),census(6,K33),census(10,P)]);
```
