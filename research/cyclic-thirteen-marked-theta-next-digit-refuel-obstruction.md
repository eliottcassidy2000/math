# The ten-edge score-preserving theta cannot refuel by three edges

The [sharp mod-9 score-preserving repair](https://github.com/eliottcassidy2000/math/blob/ed2b41d223747fc7e5dd8675c21b5cca8f2277c4/research/cyclic-thirteen-score-preserving-ternary-exact-ten.md) has an integer theta witness with path corrections (+6,−3,−3). Keeping that exact mod-9 table, the next lift to modulus 27 requires **at least four additional physical comparisons** beyond the theta. This is a marked continuation lower bound, not a lower bound of fourteen for all possible mod-9 witnesses.

Write B for the repaired matrix and K for the named mod-3 right kernel in the original sparse-repair replay. For each basis vector v lift to L(v)=v+3w by solving B w=−Bv/3 mod 3. This is possible because the mod-9 Schur defect is zero. In the fixed increasing free-column kernel basis, the target second defect −LᵀBL/9 modulo 3 on the upper triangle is
```
1 0 0 2 0 0 1 0 0 1 2 0 0 2 2 0 2 1 2 0 1
```
The next correction has the form 9E. Its two requirements are row sums zero modulo 3 and restriction of E to K equal to this 21-entry target. These are linear equations over F₃: an edit on ij gives +1 in row i, −1 in row j, plus 21 entries from the wedge of the named coordinate reads. Include all ten theta columns, freely reusable. Enumerate every three-element subset of the other 68 columns and test consistency by elimination; all 50,116 tests fail. Allowing zero coefficients automatically includes smaller expansions. Thus merely keeping the old graph plus one small patch cannot repair the next digit.

Here is the replay segment; prepend the definition of data(p) from the [original sparse-repair replay](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md):
```js
const {E}=data(3),m=x=>(x%3+3)%3;
const theta=new Set("0,9 0,4 1,4 1,6 6,12 9,12 0,10 2,10 2,11 9,11".split(" "));
const base=E.filter(e=>theta.has(e.ij.join())), rest=E.filter(e=>!theta.has(e.ij.join()));
const T=[1,0,0,2,0,0,1,0,0,1,2,0,0,2,2,0,2,1,2,0,1];
function passes(extra){
 const S=base.concat(extra),A=Array.from({length:34},(_,r)=>[
  ...S.map(e=>r<13?+(e.ij[0]===r)-+(e.ij[1]===r):e.v[r-13]),r<13?0:T[r-13]
 ].map(m));
 let a=0;
 for(let j=0;j<S.length;j++){
  const i=A.findIndex((z,i)=>i>=a&&z[j]); if(i<0)continue;
  [A[i],A[a]]=[A[a],A[i]];
  if(A[a][j]===2)A[a]=A[a].map(x=>m(2*x));
  for(let k=a+1;k<A.length;k++)if(A[k][j]){
   const c=A[k][j]; A[k]=A[k].map((v,h)=>m(v-c*A[a][h]));
  }
  a++;
 }
 return !A.slice(a).some(x=>x.at(-1));
}
let checks=0;
for(let i=0;i<68;i++)for(let j=i+1;j<68;j++)for(let k=j+1;k<68;k++){
 checks++;if(passes([rest[i],rest[j],rest[k]]))throw Error("unexpected lift");
}
if(checks!==50116)throw Error("census");
```
Exact zero row sums imply the modular tests used here, so the exclusion holds for both versions. This sharpens the distinction between an optimal small witness and a reusable one, without asserting that a different ten-edge witness cannot persist.
