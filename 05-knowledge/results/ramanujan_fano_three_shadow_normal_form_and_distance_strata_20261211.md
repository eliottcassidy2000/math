# The width-seven Fano clock: three shadows pick out a Frobenius eigenline

**PROVED + FINITE-EXACT, cyclic three-probe banks only.** Take three
reference pairs (a_i,b_i), and in column z use their translates
(a_i+z,b_i+z) over F_7. Assume a_i and b_i are separately distinct and
the six off-matching differences b_j-a_i (i≠j) are distinct. This is
the natural saturated small-plane shadow chart of
[Fermat's construction](fermat_fano_nondiagonal_fixed_one_lie_exact_threshold_20261211.md).
[Heraclitus](heraclitus_fano_cyclic_one_lie_unique_affine_bank_20261211.md)
found the unique good affine class by a larger exact shadow census.
Here the normalization yields its algebraic form: **the two other
coordinate shadows obey the same packing if and only if the bank corrects
one lie.** In the good class all pairs differing in two or three target
coordinates have distance at least four; the 441 distance-three pairs
change just one coordinate, equally spread among the axes.

## Reduce the search to 12 normalized matches

Let delta be the one missing off-matching difference. Their sum is
2(sum b_i−sum a_i)=−delta in F_7. Replacing b_i by b_i−delta normalizes
the missing value to zero and makes the two sums equal. A common
translation then makes their sums zero. This normalization is unique
under independent translations of the two reference coordinate sets
and preserves all response distances.

The only zero-sum three-subsets of F_7 are
016, 025, 034, 124, 356 (a string denotes its digit set). Checking the
six matchings for each ordered pair leaves 12 normalized triples:
   
| Form (up to common scale and swapping axes) | Normalized | Labelled | Minimum distance | Minimum pairs |
|---|---:|---:|---:|---:|
| x in D={1,2,4}, y=x | 2 | 98 | 0 | 147 |
| x in {0,1,6}, y=2x | 6 | 294 | 2 | 21 |
| x in D, y=3x | 4 | 196 | 3 | 441 |

Translations lift each normalized entry 49 ways. In the last row the
other slope is 5=3^(-1), and x can range over D or −D. This proves the
algebraic class decomposition without assuming all cyclic triples have
distinct projections.

## Why the other axes supply the missing data

The probe lines in F_7^3 have direction (1,1,1). Taking the section
z=0 represents them by (x,y,0). Rotating coordinates to (y,z,x) and
subtracting the new third coordinate gives the reference pair
(y−x,−x). On the third form the slope is changed from c to
−1/(c−1). The fixed slopes satisfy c²−c+1=0, with roots 3 and 5.
For c=3 the new first-coordinate set is 2D, which equals D; for c=5
it is 4D, also D. Thus cyclically permuting the three axes is a genuine
symmetry of the normalized good bank, not merely a symmetry of its
coverage count. Its three pairwise differences are scaled Singer sets.
The multiplier 2 is literally Frobenius on multiplicative exponents of
F_8: for a root u of u³+u+1=0, u+u²+u⁴=0, and the exponents {1,2,4}
are its degree-three Frobenius orbit. This observation is in the exponent
coordinate; it does not identify the probe operation with field addition.

Rotating the diagonal form creates a repeated projected coordinate.
For the middle form, the three slopes under cyclic rotation are 2,6,4,
and the chart at slope 6 fails off-matching injectivity: a cross value
is zero and repeats. The three-shadow criterion therefore distinguishes
the one successful class even without comparing distances. To certify
the actual code distances, read the zero queries of target (x,y,z) in
track i as the **set** {z,x−a_i,y−b_i}. Its symmetric differences give
the table above with no path-count surrogate. In the good class the
distance minima by number of changed coordinates are 3,4,4, attained on
441,63,21 unordered pairs respectively. Cyclic symmetry splits the
first count as 147 per axis. The finite check below proves these minima.

[S68](../../00-navigation/S68.md) preserves a cyclic Frobenius action but
warns not to replace the action by an orbit-size summary. The same
distinction appears here: a single packed shadow is identical across
three classes, while rotating the section retains the matched pairs.
The [Singer construction and its difference-set extraction, §4.1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v20i1p38/pdf/#page=9)
give the classical cyclic incidence interpretation; the section criterion
and target-distance strata are specific to this reader. No conclusion is
made about noncyclic query banks or larger Singer orders.

```js
const m=x=>(x%7+7)%7;
const T=[[0,1,6],[0,2,5],[0,3,4],[1,2,4],[3,5,6]];
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const sig=S=>S.map(([a,b])=>7*a+b).sort((a,b)=>a-b).join(',');
function good(S) {
  const f=[];
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j) f.push(m(S[j][1]-S[i][0]));
  return !f.includes(0)&&new Set(f).size===6 &&
    [0,1].every(j=>new Set(S.map(p=>p[j])).size===3);
}
const turn=S=>S.map(([a,b])=>[m(b-a),m(-a)]);
function span(S){
  const keys=new Set();
  for(let c=1;c<7;c++)for(const swap of [false,true])
    keys.add(sig(S.map(([a,b])=>[m(c*(swap?b:a)),m(c*(swap?a:b))])));
  return keys;
}
const reps=[[[1,1],[2,2],[4,4]],[[0,0],[1,2],[6,5]],[[1,3],[2,6],[4,5]]];
const kinds=reps.map(span), counts=[0,0,0];
for(const A of T)for(const B of T)for(const p of perms) {
  const S=A.map((a,i)=>[a,B[p[i]]]);
  if(!good(S)) continue;
  const j=kinds.findIndex(k=>k.has(sig(S)));
  if(j<0 || (good(turn(S))&&good(turn(turn(S))))!==(j===2)) throw Error("projection");
  counts[j]++;
}
if(String(counts)!=="2,6,4") throw Error("normal form");
function pop(x){let s=0;for(;x;x&=x-1)s++;return s;}
const expected=[[0,147],[2,21],[3,441]];
for(const [j,S] of reps.entries()){
  const T=[],W=[];
  for(let x=0;x<7;x++)for(let y=0;y<7;y++)for(let z=0;z<7;z++){
    T.push([x,y,z]);let w=0;
    for(let i=0;i<3;i++)for(const q of [z,m(x-S[i][0]),m(y-S[i][1])]) w|=1<<(7*i+q);
    W.push(w);
  }
  const min=[Infinity,Infinity,Infinity,Infinity],hits=[0,0,0,0];
  for(let u=0;u<W.length;u++)for(let v=0;v<u;v++){
    const k=T[u].filter((x,i)=>x!==T[v][i]).length,d=pop(W[u]^W[v]);
    for(const l of [0,k]){
      if(d<min[l]){min[l]=d;hits[l]=0;}
      if(d===min[l]) hits[l]++;
    }
  }
  if(String([min[0],hits[0]])!==String(expected[j])) throw Error("distance");
  if(j===2&&(String(min.slice(1))!=="3,4,4"||String(hits.slice(1))!=="441,63,21"))
    throw Error("strata");
}
```
