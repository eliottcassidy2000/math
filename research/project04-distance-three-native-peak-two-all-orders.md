# Native Newton distance three: peak-two address counts at every order

The [odd-inventory construction](https://github.com/eliottcassidy2000/math/blob/c41938208b6fc539c580b1111caaa05c098c4702/research/project04-native-codes-minimal-addresses-odd-factor-count.md) attains the address bound for odd g≥11 at h=3; the [even construction](https://github.com/eliottcassidy2000/math/blob/9e1f56dfab08ab1be730d05b321436271227f61d/research/project04-odd-native-newton-path-parity-augmentation.md) does so for even g≥10. Here is the entire remaining frontier for one whole-read lie or two erasures. Work over the original DVR, equal native factor degree d, allowed peak rank 2d, and genuine histogram counts (integers, not counts reduced modulo the residue characteristic).

```
g             1  2  3  4  5   6   7   8   9   >=10
min addresses 3  5  6  7  9  10  11  13  14  ceil(3g/2)
```
Every optimum can also attain the absolute total rank 3gd. The address lower bounds hold even if a scheme is allowed to spend more than 3gd total rank under the 2d peak.

## Exact signed-cut test

At peak 2d a nontrivial read is either a singleton or an unordered pair of distinct named blocks. A nonzero fractional tag for a singleton can be replaced by zero without changing what that read distinguishes. Doubling one block is also equivalent to a singleton. Two distinct factors can occur together at this peak only with two native zero tags. Write a pair-read bank as a graph, with singleton multiplicities s_i. It corrects distance three if and only if for every signed nonempty support x∈{−1,0,1}^g, the count
```
# {pair reads ij : x_i+x_j≠0} + Σ_{i:x_i≠0} s_i
```
is at least three. Necessity is obtained by taking two profiles using just depths zero and one on the positive and negative support, respectively. Sufficiency follows by choosing a depth where the profiles differ. In particular a connected component of nonzero signs gives a cut contribution, and at full support the criterion is a minimum monochromatic-edge count plus singletons. Thus a cut/connectivity criterion alone is insufficient for the address lower bound.

Each block must occur in at least three separate reads. At R=ceil(3g/2) the only possible nonredundant inventories are:
- even g: a 3-regular paired graph;
- odd g: a 3-regular inventory with one singleton, or all pair reads with one vertex of degree four and the rest degree three.
For a pair of vertices of total incidences d_i,d_j, their opposite-sign support forces multiplicity at most floor((d_i+d_j−3)/2). This makes the first two cases simple and permits at most a double edge incident to the sole degree-four vertex in the last case. These are all graphs to be checked even if the rank budget had not been fixed at 3gd.

## Finite exceptions and propagation

An exact replay below rules out the address lower bound at g=3,4,5,6,8, and verifies optimal 3gd banks one read above it. The case g=1 needs three appearances. For g=2, the swapped profile requires at least three singleton reads, and both names together require six appearances, hence at least five addresses. Use one paired read and two singletons per name to attain it. At g=7 and g=9 the lower bound is attained, as verified below; for g≥10 use the cited even and odd constructions.

There is an additional three-distance operation: a name incident with exactly three pair reads and no singleton can be replaced by a triangle, attaching the old three neighbors to its three distinct new vertices. This adds two names, three addresses and six native copies, preserving distance three even when the old graph was not 3-edge-connected. To see it, inspect the three signed values on the triangle. If all are equal and nonzero, all three new interior sums already detect the difference; if all are zero use the old code with zero at the replaced vertex. If two values agree and the other differs, use the repeated value at the old vertex, losing at most one external detection and gaining at least one internal detection. If this creates the all-zero old vector, the lone nonzero triangle value is detected twice inside and once at its external attachment. If all three values are different, use a nonzero old value, lose at most two external detections and gain exactly the two nonzero internal sums. Thus the g=7 witness can propagate to every larger odd g, including nine. This proof uses the signed comparison criterion, not an assertion that ternary replacement preserves every graph min-cut property.

## Exhaustive certificate (JavaScript)

The order of the singleton or degree-four vertex is immaterial. The verifier first checks full supports, then tests proper supports only where the guaranteed boundary contribution could be smaller than three.
```js
const W = {
  3:[[1,1,1],["01","02","12"]],
  4:[[0,0,1,1],["01","02","03","12","13"]],
  5:[[0,0,0,1,2],["01","02","03","12","13","24"]],
  6:[[0,0,0,0,1,1],["01","02","03","12","13","24","35","45"]],
  7:[[0,0,0,0,0,0,1],["01","02","03","12","13","24","35","45","46","56"]],
  8:[[0,0,0,0,0,0,0,2],["01","02","03","12","13","24","35","45","46","56","67"]],
  9:[[0,0,0,0,0,0,0,0,1],["01","02","03","12","13","24","35","45","46","57","67","68","78"]]
};
function valid(n,G,S){
  const all=(1<<n)-1, pc=x=>x?1+pc(x&(x-1)):0;
  function dist(P,N){
    let v=S.reduce((t,s,i)=>t+(((P|N)>>i&1)?s:0),0);
    const z=i=>(P>>i&1)-(N>>i&1);
    return v+G.filter(([i,j])=>z(i)+z(j)!==0).length;
  }
  for(let P=0;P<=all;P++)if(dist(P,all^P)<3)return false;
  for(let I=1;I<all;I++){
    let cut=G.filter(([i,j])=>(I>>i^I>>j)&1).length;
    for(let i=0;i<n;i++)if(I>>i&1)cut+=S[i];
    if(cut>=3)continue;
    for(let P=I;;P=(P-1)&I){
      if(dist(P,I^P)<3)return false;if(!P)break;
    }
  }
  return true;
}
function existsAtLower(n,heavy){
  const S=Array(n).fill(0);
  if(n%2&&!heavy)S[0]=1;
  const total=S.map((_,i)=>heavy&&i===0?4:3);
  const rem=total.map((v,i)=>v-S[i]), G=[];
  function go(i){
    if(i===n)return valid(n,G,S);
    function add(j,left){
      if(j===n)return !left&&go(i+1);
      const cap=Math.min(left,rem[j],Math.floor((total[i]+total[j]-3)/2));
      for(let m=0;m<=cap;m++){
        rem[j]-=m;for(let k=0;k<m;k++)G.push([i,j]);
        const ok=add(j+1,left-m);
        for(let k=0;k<m;k++)G.pop();rem[j]+=m;
        if(ok)return true;
      }
      return false;
    }
    return add(i+1,rem[i]);
  }
  return go(0);
}
for(const n of [3,4,5,6,8]){
  if(existsAtLower(n,false)||(n%2&&existsAtLower(n,true)))throw Error('lower '+n);
}
for(const [nText,[S,E]] of Object.entries(W)){
  const n=+nText, G=E.map(x=>[+x[0],+x[1]]);
  for(let i=0;i<n;i++)if(S[i]+G.filter(e=>e.includes(i)).length!==3)throw Error('rank '+n);
  if(!valid(n,G,S))throw Error('witness '+n);
}
```

Three archive comparisons: [sparse Hall MaxCut](https://github.com/eliottcassidy2000/math/commit/e2c9c1f84f5df468e24ae5496a48f6169824b3bb) likewise converts signed local choices to a cut while keeping actual support sizes; [triangle-kernel integral glue](https://github.com/eliottcassidy2000/math/commit/8be91327e0a9b910b7ae0a90ffbded7d4debc2e6) is a distinct place where the whole triangle sees a comparison missed by a rational splitting; [small square-sum graphs](https://github.com/eliottcassidy2000/math/commit/cdd1d59640afc802a0ba9ae0ab3351b04564ea4f) retain small exceptional degrees before the recursive regime.
