# The four-symbol crossing obstruction is already minimal at four states

December 11, 2026. [Shannon's rook-graph criterion](https://github.com/eliottcassidy2000/math/commit/2f5ed59539889c2698b51f7ea3aa69838c4d5c4b) gives the exact local crossing alphabet, with both vertical inputs retained, and shows that two response classes at each receiver can still require four relay symbols for a sufficiently large alphabet. The first example needs **only four physical states**, the smallest possible, and at this size the obstruction is **unique up to permutations of rows and columns and transpose**. There are exactly 144 labeled two-profile conflict boards requiring four symbols.

One witness is
~~~text
0220
0331
1231
1320
~~~
Write the entry at \((a,b)\) as \(2R_a(b)+L_b(a)\) for bits \(R_a(b),L_b(a)\). Use the four-state nearest-neighbor rule \(F(a,b,c)=L_b(a)\oplus R_b(c)\) (outputs lie in the two distinguished states 0 and 1). Each row and each column of its crossing has just two response classes. The crossing conflict graph has four chromatic colors, even though its edges are the horizontal and vertical complete-bipartite clashes induced by the two sets of bit partitions. In contrast, the universal modular relay \(a+b\bmod q\) works for any alphabet of size \(q\), so an alphabet of at most three states could not witness the four-symbol obstruction.

## Certificate for exhaustion

For a proposed three-coloring, the \(i\)-th color may occur in at most one response class of each row and at most one response class of each column. Extend these choices (arbitrarily where unused) to three-bit masks \(A_a,B_b\), one per row and column. A coloring exists if and only if for every cell some \(i\in\{1,2,3\}\) has \((A_{a,i},B_{b,i})=(R_a(b),L_b(a))\). Sufficiency follows by assigning such an \(i\) to each cell. This is an exact zero-error side-information problem in the sense of [Witsenhausen's chromatic formulation](https://doi.org/10.1109/TIT.1976.1055607), with the two receiver types represented by the rows and columns.

For any one assignment of a row mask, intersect the eight admissible column masks with the constraints for that row. This removes a branch precisely when a column has no admissible mask. At the first row only mask weights 0, 1, 2, 3 need be tried, since permuting the colors is free. The census therefore needs no graph-isomorphism or SAT library.

Normalize row bits to vanish in the first column by independently complementing each row label, and column bits to vanish in the first row by independently complementing each column label. These changes preserve all conflict edges. Sorting the four normalized row patterns costs no further cases: after permutation, normalize column bits again. There are \(\binom{11}{4}=330\) sorted multisets of the eight row patterns and \(2^{12}\) ways to choose the remaining column bits. The code checks all \(1,351,680\) combinations exactly and finds 78 failures. To count labeled conflict boards, a sorted multiset with multiplicities \(a_i\) gives \(4!/\prod a_i!\) different orders of its row patterns; for any fixed order column renormalization is a bijection on the column-bit arrays. This gives 144 labeled boards in total. Taking the canonical normalized string over all ordered row/column permutations and transpose puts every failure in one orbit, represented by
~~~text
0022
0123
1033
1132
~~~
This classifies the stated local four-state relay model. It does not lower-bound arbitrary planar simulators or models that omit a vertical input.

## Exact census replay

```js
const N=8,F=new Uint8Array(4*N);
for(let t=0;t<4;t++)for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(let i=0;i<3;i++)
  if(2*(a>>i&1)+(b>>i&1)===t)F[t*N+a]|=1<<b;
function colorable(T,q){
 function rec(r,C){
  if(r===q)return true;
  for(let a=0;a<N;a++){
    if(r===0&&a!==0&&a!==1&&a!==3&&a!==7)continue;
    let D=[],j=0;
    for(;j<q;j++){const v=C[j]&F[8*T[r*q+j]+a];if(!v)break;D.push(v);}
    if(j===q&&rec(r+1,D))return true;
  }
  return false;
 }
 return rec(0,Array(q).fill(255));
}
let T=new Uint8Array(16),count=0,B=[];
for(let a=0;a<8;a++)for(let b=a;b<8;b++)for(let c=b;c<8;c++)for(let d=c;d<8;d++){
 let R=[a,b,c,d];
 for(let L=0;L<4096;L++){
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)
    T[4*i+j]=(j?2*(R[i]>>(j-1)&1):0)+(i?(L>>(4*(i-1)+j)&1):0);
  if(!colorable(T,4))B.push(Array.from(T).join(''));
  count++;
 }
}


const perm=a=>a.length? a.flatMap((v,i)=>perm([...a.slice(0,i),...a.slice(i+1)]).map(t=>[v,...t])):[[]];
const P=perm([0,1,2,3]);
function canonical(T){
 let best="9999999999999999";
 for(let X of P)for(let Y of P)for(let sw=0;sw<2;sw++){
  const v=(i,j)=>sw?((T[Y[j]*4+X[i]]&1)*2+(T[Y[j]*4+X[i]]>>1)):T[X[i]*4+Y[j]];
  let z="";
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)z+=2*((v(i,j)>>1)^(v(i,0)>>1))+((v(i,j)&1)^(v(0,j)&1));
  if(z<best)best=z;
 }
 return best;
}
let orbits=new Map(),labeled=0;
for(const T of B){
 const q=T.split("").map(Number);
 const row=Array.from({length:4},(_,i)=>q.slice(4*i,4*i+4).map(v=>v>>1).join(""));
 const n=24/[...new Set(row)].reduce((a,s)=>a*[1,1,2,6,24][row.filter(r=>r===s).length],1);
 const rep=canonical(q),v=orbits.get(rep)??[0,0];v[0]++;v[1]+=n;orbits.set(rep,v);labeled+=n;
}
if(count!==1351680||B.length!==78||labeled!==144||orbits.size!==1||!orbits.has("0022012310331132"))throw Error("census");
console.log({count,sortNormalized:B.length,orbits:[...orbits],labeled});
```
