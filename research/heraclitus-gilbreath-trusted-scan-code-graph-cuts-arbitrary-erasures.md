# The trusted Pascal scan code is exactly a graph cut code

The [one-common-puncture calculation](https://github.com/eliottcassidy2000/math/blob/357a203132a74eb43d819e8a9f581383347b871a/research/gilbreath-safe-bank-any-single-omitted-scan.md) and [prefix-distance staircase](https://github.com/eliottcassidy2000/math/blob/0708ed8d39cbac566a16b3596a3034ee4c9981ab/research/heraclitus-gilbreath-trusted-base-distance-every-prefix.md) concern two special report-erasure patterns. A fixed coordinate change converts **arbitrary individual report erasures** into ordinary edge deletions. It also shows that dropping a suffix need not be the best way to shorten scans.

## Exact graph representation

Work in one normalized lane L=2^b with trusted base. Let P denote the Boolean Pascal transform on L coordinates, with P²=I over F₂. The underlying differences expose y_1,...,y_(L−1), while y_0 is unused. Set x=P y; changing y_0 adds a global constant to x. Each retained report (v,j) with v a dyadic power below L becomes

    R(v,j)=x_j+x_((j+v) mod L).

Indeed R(v,·)=P S^v P x for zero-filled downshift S. On the basis column at g, the cited conjugation argument leaves precisely e_g+e_(g−v mod L). Taking rows gives the displayed formula. This retains every report label, including the separate copies when v=L/2 makes two report labels share an unordered edge. It does not require treating the different bands as independent.

Form a multigraph with vertices 0,...,L−1 and a named edge for each retained report slot. The code is exactly the edge incidence image (the cut space). Consequently:

- The rank equals L minus the number of connected components. All physical varying coordinates are recoverable with no errors iff the surviving graph is connected.
- In the connected case the report-code distance is the global edge min-cut, counting multiplicity. If disconnected, there is already an invisible nonconstant coordinate choice. The minimum nonzero report weight is then the smallest edge min-cut among the nontrivial components.
- An erasure of a whole shared scan j deletes the oriented labels with tail j, not necessarily both directed labels of an antipodal edge. An individual report erasure deletes exactly its one edge.
- After the erasure pattern is known and the remaining distance is at least three, one wrong remaining report can be decoded using any spanning tree. For each nontree edge take the XOR along its fundamental cycle. The resulting error syndromes of single edges are nonzero and pairwise distinct because no cut has one or two edges. Linear independence of the syndrome basis follows from each nontree edge appearing by itself among nontree edges in its own fundamental cycle.

This conditions on the original trusted base. The [fourteen-check repair of that assumption](https://github.com/eliottcassidy2000/math/blob/a4b0ec4071fdf99996fca22b36509cf9dfd9c415/research/heraclitus-gilbreath-safe-bank-exact-untrusted-base-one-error-repair.md) treats a different full-horizon question.

## A finite puncture design that a suffix misses

At L=16, the exact min-cut over all choices of up to five shared deleted scans is tabulated below. Distance zero records possible loss of recoverability. The range is over choices with the indicated number deleted.

    deleted        minimum         maximum
       0               8               8
       1               4               4
       2               3               4
       3               2               4
       4               1               4
       5               0               3

With five deletions, the positions {0,1,4,6,7} retain distance three. A suffix of five leaves distance one. Exactly 784 five-deletion choices retain distance three, from the 4,368 choices. Thus the arbitrary-slot design can drop five scans and still correct a single wrong surviving report; the suffix can only drop two at this lane length. These are finite design statements, not a claim about an optimal larger lane, or about prime gap correlations.

## Replay

First verify the named row identity on every basis input through b=6, then use an exact multigraph global minimum cut for the finite punctuation counts. The identity, rank and min-cut correspondence themselves are proved above.

```js

for(let b=1;b<=6;b++){
 const L=1<<b;
 for(let g=0;g<L;g++)for(let v=1;v<L;v*=2)for(let j=0;j<L;j++){
  let actual=0;
  for(let h=j;;h=(h-1)&j){
   if(v+h<L && ((v+h)&g)===g)actual^=1;
   if(!h)break;
  }
  const expect=Number(j===g)^Number((j+v)%L===g);
  if(actual!==expect)throw Error([b,g,v,j]);
 }
}


function graph(L,E){
 const A=Array.from({length:L},()=>new Int16Array(L));
 for(let j=0;j<L;j++)if(!(E>>j&1))for(let v=1;v<L;v*=2){let k=(j+v)%L;A[j][k]++;A[k][j]++;}
 return A;
}
function cut(A){
 const H=A.map(r=>Int16Array.from(r)),U=H.map((_,i)=>i);let ans=Infinity;
 for(;U.length>1;){
  const seen=new Uint8Array(H.length),W=new Int16Array(H.length);
  let prev=-1;
  for(let j=0;j<U.length;j++){
   let s=-1;for(const h of U) if(!seen[h]&&(s<0||W[h]>W[s]))s=h;
   seen[s]=1;
   if(j===U.length-1){ans=Math.min(ans,W[s]);if(!ans)return 0;
    for(const h of U)if(h!==s&&h!==prev)H[prev][h]=H[h][prev]=H[prev][h]+H[s][h];
    U.splice(U.indexOf(s),1);
   }else for(const h of U)if(!seen[h])W[h]+=H[s][h];
   prev=s;
  }
 }
 return ans;
}
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
let T=[];
for(const L of [4,8,16])for(let m=0;m<=Math.min(5,L/2);m++){
 let lo=Infinity,hi=-1,ll=0,hh=0,C={};
 for(let E=0;E<1<<L;E++)if(pop(E)===m){const d=cut(graph(L,E));C[d]=(C[d]??0)+1;if(d<lo){lo=d;ll=E;}if(d>hi){hi=d;hh=E;}}
 T.push([L,m,lo,hi,ll,hh,C]);}
console.log(T);
```
