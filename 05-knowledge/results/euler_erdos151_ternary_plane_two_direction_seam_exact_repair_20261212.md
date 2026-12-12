# Two fixed directions in the ternary plane: exact third-direction repair cost

[Kaczynski's ternary relation-rank theorem](https://github.com/eliottcassidy2000/math/blob/06749f4d7a2d09b711aa6b138e1e368d1067050f/05-knowledge/results/kaczynski_erdos151_ternary_degree_eighteen_dual_relation_rank_20261212.md) glues a new K_(3,3,3) pocket across one old direction by respecting its three transversal triangles. What if two directions have already been fixed? Here is the exact seam test and the sharp local price of changing them.

Put the two old directions at (1,0),(0,1) in F3². Every valid old coloring is an independent choice of six binary, nonconstant 3-edge words: three horizontal lines and three vertical lines. There are 6^6=46,656 assignments. The two allowed alternative third directions are d_s=(1,s), s=+1 or -1. Each one separately completes a K_(3,3,3); this note never adds both simultaneously, which would make K9.

## Exact local test

Consider a prospective diagonal edge from x to x+d_s. The two 2-edge routes through x+(1,0) and x+(0,s) are its only mixed triangle constraints. If a route's two old edges both have color c, forbid c on the new edge; otherwise it imposes nothing. There is no mixed triangle with two new diagonal edges and one old edge: twice the new direction is the same inverse pair. The only remaining new triangles are the three pure diagonal lines.

Consequently:
1. A diagonal fails immediately if both colors are forbidden by its two routes.
2. If no diagonal fails this way, extendibility fails precisely when a pure diagonal line has all three of its edges forced to one color.

In any other case choose allowable edge colors independently for each diagonal line so at least one of each occurs. This proves the test without search. It also works on every coset of the active plane in a larger graph if no other mixed triangle involves the new direction. Changing old edges there is a local operation only; it may require a further check if other planes use them.

## Counts and physical repairs

The complete exact census of old assignments is:
- **5,796** admit both alternative choices (separately).
- **13,416** admit only d_+, and **13,416** only d_-.
- **14,028** admit neither without changing an old edge.

For a specified diagonal, 19,212 assignments extend. Among its failures there are exactly 48 assignments with no individually conflicted edge: in all 48 the obstruction only appears upon taking a pure diagonal return; exactly two of its three lines are forced monochromatic. For example with word masks [2,2,4,2,1,1] the local edge tests all pass but two returns fail. Thus a pairwise witness at each new edge is strictly weaker than closure of the whole line.

Allow a repair to flip one old edge at a time while maintaining all six old lines nonmonochromatic. One line's six words form a 6-cycle under a single flip; the full repair graph is its sixfold Cartesian product. Multi-source BFS from the exact success set gives the following counts at distances 0,1,2,3,4:

| What the repaired old colors must admit | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| The specified diagonal | 19,212 | 18,408 | 7,920 | 1,104 | 12 |
| At least one of the two directions | 32,628 | 13,776 | 252 | 0 | 0 |
| Both alternative directions separately | 5,796 | 16,704 | 17,496 | 6,516 | 144 |

So the sharp worst-case physical price drops from four flips to **two** if one preserves the option to select the orientation *after* inspecting the two old axes. The distance-four example for the fixed diagonal is [3,5,6,4,2,1]; the adaptive distance-two example is [5,5,2,6,1,1]. The old masks are the horizontal lines indexed by second coordinate, then vertical lines indexed by first coordinate, and bit ranks increase along the positive direction. Neither this adaptive repair nor its obstruction is a result about general #151; the statement is an exact theorem for this local marked seam.

### JavaScript replay

```js

const S=[1,2,3,4,5,6], d=3**6, N=6**6, checks=[];
const ID=(i,j)=>3*((i%3+3)%3)+((j%3+3)%3);
function read(w){let h=w;return Array.from({length:6},()=>{const k=h%6;h=(h-k)/6;return S[k];});}
function test(w,sign){
 const a=read(w),H=(i,j)=>a[(j+3)%3]>>((i+3)%3)&1, V=(i,j)=>a[3+(i+3)%3]>>((j+3)%3)&1;
 const F=[], conflicts=[];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){
  const x=H(i,j),y=V(i+1,j+(sign===1?0:-1)),u=V(i,j+(sign===1?0:-1)),v=H(i,j+sign);
  let t=3;if(x===y)t&=~(1<<x);if(u===v)t&=~(1<<u);F[ID(i,j)]=t;if(!t)conflicts.push(ID(i,j));
 }
 let monoch=0;for(let k=0;k<3;k++){
  const f=[0,1,2].map(i=>F[ID(i,k+sign*i)]);
  if(f[0]===f[1]&&f[1]===f[2]&&f[0]!==3&&f[0]!==0)monoch++;
 }
 return {ok:!conflicts.length&&!monoch,conflicts:conflicts.length,monoch};
}


function study(mode){
const Q=[],D=new Int8Array(N).fill(-1);
for(let w=0;w<N;w++){const a=test(w,1).ok,b=test(w,-1).ok;if(mode===0?a:mode===1?a||b:a&&b) {Q.push(w);D[w]=0;}}
for(let i=0;i<Q.length;i++){
 const w=Q[i],a=read(w); 
 for(let j=0,p=1;j<6;j++,p*=6)for(let k=1;k<=6;k++){const b=k^a[j];if(!b||(b&(b-1)))continue;const z=w+(k-a[j])*p;if(D[z]<0){D[z]=D[w]+1;Q.push(z);}}
}
const h={},ex={};
for(let i=0;i<N;i++){h[D[i]]=(h[D[i]]??0)+1;ex[D[i]]??=read(i);}
return {h,ex};
}

const tab=[0,1,2].map(study);
if(JSON.stringify(tab.map(x=>Object.values(x.h)))!==
  "[[19212,18408,7920,1104,12],[32628,13776,252],[5796,16704,17496,6516,144]]")
 throw Error("repair histogram mismatch");
let both=0,l=0,r=0,neither=0,pure=0;
for(let w=0;w<N;w++){
 const a=test(w,1),b=test(w,-1);
 if(a.ok&&b.ok)both++;else if(a.ok)l++;else if(b.ok)r++;else neither++;
 if(!a.conflicts&&a.monoch){if(a.monoch!==2)throw Error("unexpected pure gate");pure++;}
}
if(String([both,l,r,neither,pure])!=="5796,13416,13416,14028,48")throw Error("seam totals mismatch");
console.log(tab,[both,l,r,neither,pure]);
```

## Repair while protecting all of one direction

Repeat exactly the same BFS but forbid flips on the three horizontal lines. There is still a repair to every prescribed target, and the worst prices remain four for a fixed diagonal and two for the adaptive diagonal. At distances 0,1,2,3,4 the counts are respectively (19212,15168,10512,1680,84) and (32628,12624,1404,0,0).
The stronger sparsity constraint of allowing flips on **only one chosen vertical line** still permits an adaptive repair for every input: the exact distance counts are (32628,12624,1368,36) for distances 0 through 3. With a fixed diagonal and that one-line rule, 1584 inputs admit no repair at all. In this regime keeping the two possible completions available matters even for existence, not just for the distance.

To reproduce the first calculation, in study's neighbor loop append `j<3||` to the start of the skip condition. For the second, at each starting state try the six target masks on each of the three vertical lines separately. Use shortest path distance on the hexagon of allowed masks and pick the cheapest accepting mask (including the starting mask). Equivalently, a mask-pair distance is its bit Hamming distance: a length-two path via the all-zero or all-one word, if encountered, can go via the other intermediate word; opposite complementary masks are distance three along the hexagon. The 1584 failures are exactly those with no accepting mask on any of the three lines.
