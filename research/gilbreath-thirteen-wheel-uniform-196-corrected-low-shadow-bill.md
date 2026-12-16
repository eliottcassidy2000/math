# The uniform 196 crown profiles fail after the corrected high tariff

Use the [two-coordinate 197 proof](https://github.com/eliottcassidy2000/math/blob/e4b3805525927ef04a32564db7436d5310f91188/research/gilbreath-thirteen-wheel-capacity-197-two-coordinate-shadow.md), [joint high surplus 196 proof](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md), and [Gauss's uniform-profile replay](https://github.com/eliottcassidy2000/math/blob/5bd161771827e81aa6e4be35e924e7407ed9d620/research/gauss-gilbreath-crown-ordinary-row-shadow-and-uniform-196.md). The corrected high-side bill leaves three of the 15 coordinate-uniform profiles. All three fail a separate charging test on the **low-side shadow**. Thus a 196-row bank, if it exists, really must have nonuniform coordinate degrees. This is not a global cap of 195 or a theorem about actual prime gaps.

When a high row deletes an extra named coordinate, it keeps w−1−s unnamed coordinates, not w−2−s. Consequently the elapsed high-side costs per weight w=7,…,11 in thirty-fifths are
```
0       0       525
2030    1400    0
6090    7560    900
15855   25830   5850
47495   88550   26400
```
Columns are 00, 10+01, 11. All columns are still discretely convex. Replacing the old table accordingly leaves precisely (x,y,i,j)=(95,101,43,55), (96,100,43,55), (98,98,44,54).

## Charge the lighter rows before taking upper shadows

A family of size 196 cannot contain a row of weight two or three. A weight-two row forces every other row into the complementary 11 coordinates. A weight-three row permits only four subset patterns on its support (empty, or one of three singletons), giving four separate families on 10 coordinates. The [two-sided shadow bound](https://github.com/eliottcassidy2000/math/blob/1b88f6b3a6b1cb5ce372ea3b63922b4d502558bb/research/gilbreath-crown-two-sided-shadow-capacity-steiner-equality.md) bounds their capacities by 71 and 42 respectively, both sufficient. Complements rule out weights ten and eleven as well. Thus all low rows have weights 4,5,6, including in the complementary view.

The original A baselines for slices 00,10,01,11 are valid. For a fixed weight-w low row, the total exact lift premium over all unordered pairs is computed with the same chain factor as above, with lift target 5 instead of 6 and exact/extra-name baselines (6,5,4) and 1. Its three-column charges are:
```
weight     00      10+01    11
6           0        0       0
5          44      140      50
4         252      528     156
```
Each unit of low defect 6−w therefore requires at least (44,140,50) over the pairs. Denote by invV the largest integer input whose upper-shadow output V does not exceed the stated argument. For a single pair, the original cross-slice exclusions give upper bounds on the actual sizes of its **A** slices:
```
min(invV5(462−B0), 462−B1, 462−B2)
min(invV4(462−B1), 330−ceil(B3))
min(invV4(462−B2), 330−ceil(B3))
invV3(330−ceil(B3)).
```
Here B3 is the fractional baseline 30b/7, not a B premium. Subtract the four A baselines to get available low-side slack. Again maximize any desired combined slack over the same admissible (a,b) for the pair. This relaxes the joint two-shore problem rather than silently treating B reserves as usable on A.

Taking just the sum of all four slices on the original shore, the three profiles give (available, required) equal to (2340,2574), (2574,3978), (1872,3744). They all fail.

## Replay addition

Run Gauss's replay with the corrected high-side table above, removing its final assertion that all profiles failed. Check:
```js
if(JSON.stringify(keep)!=="[[95,101,43,55],[96,100,43,55],[98,98,44,54]]")throw Error("high bill");

const inv=(f,b)=>{let l=-1,h=f.length;while(l+1<h){const z=(l+h)>>1;if(f[z]<=b)l=z;else h=z;}return l;};
function boundsA(x,y,i,j,k,l,a,b){
 let A0=6*x-5*(i+k)+4*a,A1=5*i-4*a,A2=5*k-4*a,A3=4*a;
 let B0=7*y-6*(j+l)+5*b,B1=6*j-5*b,B2=6*l-5*b,B3=Math.ceil(30*b/7);
 return [Math.min(inv(V5,462-B0),462-B1,462-B2)-A0,Math.min(inv(V4,462-B1),330-B3)-A1,Math.min(inv(V4,462-B2),330-B3)-A2,inv(V3,330-B3)-A3];
}
function aloUniform(x,y,i,j,E){
 let C=choices(x,y,[i,j],[i,j]);return Array.from({length:7},(_,w)=>w+1).map(w=>{
 const t=(w&1?44:0)+(w&2?140:0)+(w&4?50:0);
 const a=78*Math.max(...C.map(([u,v])=>{const b=boundsA(x,y,i,j,i,j,u,v);return (w&1?b[0]:0)+(w&2?b[1]+b[2]:0)+(w&4?b[3]:0);}));
 return [a,t*E];
 });
}

const out=keep.map(([x,y,i,j])=>aloUniform(x,y,i,j,6*x-13*i)[6]);
if(JSON.stringify(out)!=="[[2340,2574],[2574,3978],[1872,3744]]")throw Error("low bill");
```

Archive parallels: [Ferrers denominator minima](https://github.com/eliottcassidy2000/abstract-structures/blob/e3fa749b88bbfe710eafd5b8d631ebcc8db8d575/concepts/marked-integral-lattice/ferrers-rectangle-extremal-newton-denominator.md) suggest using an inverse extremal function; the [named Petersen seam](https://github.com/eliottcassidy2000/abstract-structures/blob/c6283a8b5d1bd48d004a11cd99aa3d37d7994995/concepts/petersen-seam-observation/README.md) keeps both sides of an overlapping charge visible; and the [private-hole distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/77c46a3d641e0acd26827393e66552bf9d7cf24c/abstract-concepts/cyclic-wheel-span-and-private-holes.md) warns against replacing named slice incidences by a rank count.
