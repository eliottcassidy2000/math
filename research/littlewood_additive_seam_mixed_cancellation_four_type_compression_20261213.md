# Mixed seam edits: four-type compression and equality at the transverse extreme

Fix an optimal binary seam on q rows, with quotient Q=F₂³ describing its eight fibers. Let a cheap edits be nonzero on the common fiber direction, and b transverse edits annihilate that direction. Work in sufficiently large rank for the fixed a,b. Before interactions their total excess is (3a+4b)q/8.

**Result.** To maximize savings for a prescribed mixture (a,b), one never needs more than four transverse types. There are only six types of eight-phase weight profile to check, and for each profile cheap rows are placed by a greedy rule. For pure transverse edits the exact maximum savings is 2T₄(b); at equality for b≥4 the edit phases are exactly the four points of an affine basis, with one forced covector on each phase and balanced multiplicities.

## Compression

A transverse type is a phase x and a nonzero linear form ℓ on Q. Its affine bit at phase y is f(y)=ℓ(x+y). Two distinct transverse types have a **mutual** edge when each has bit one at the other's phase. A mutual clique has affinely independent phases: any affine dependence gives an even sum of phases equal to zero; evaluating any participating row's affine bit gives an odd sum of ones, contradiction. Thus it has size at most four.

A saving of two occurs precisely when two edits at distinct phases both toggle their shared edge. Fix a cheap occupancy vector c and transverse type multiplicities. All different-phase cheap pairs can be made to save, and all cheap/transverse pairs with transverse bit one can save. The cheap choices can be set simultaneously: choose an independent set of kernel coordinates for the edited rows. For any fixed edited row, the differences with all other edited rows then have independent kernel components. Use those components to prescribe its cheap linear form's values on the differences, and a spare kernel direction to keep the form nonzero on the fiber.

For fixed c, transverse choices therefore contribute the weighted mutual-edge count plus a term linear in the transverse type counts (the cheap neighbors). If two populated transverse types are nonadjacent, redistributing their total multiplicity between them leaves no internal quadratic term. Move it all to the type with larger marginal score. Repetition produces an equally good or better solution on a transverse clique of size h≤4. In particular no search through 56 simultaneously populated types is needed, even when both populations are large.

## Exact finite formula

Use positive group sizes b₁,…,b_h summing to b, for h≤4, and give each of the eight phases a weight w_x equal to the number of transverse rows whose affine bit there is one. Write B=b₁+⋯+b_h. Up to permutation of the phases, the possible profiles are:

| h | weight profile |
|---|---|
| 0 | eight zeros |
| 1 | four zeros, four B |
| 2 | every subset sum twice; or b₁ and b₂ each four times |
| 3 | every subset sum once; or the four even-subset sums twice |
| 4 | b₁,…,b₄ and B−b₁,…,B−b₄ |

To see this, the affine map from Q to the simultaneous bit vector must contain the h distinct outputs with one zero and all other bits one. For h≤3 their affine span has dimension h−1. At h=2 the minimum-rank image is the odd-parity line; at h=3 it is the even-parity plane. Otherwise the image is full. Both ranks are attainable by specifying the output on the missing points of an affine basis. At h=4 the four inputs are an affine basis, so the entire image is its odd-parity affine span, with only one- and three-element subsets. For h=1 the constant-zero option is forbidden by the nonzero edit covector.

For each profile the exact maximum number of saving pairs is
```
Σ_(i<j) b_i b_j + binom(a,2) +
    max_(Σ c_x=a) Σ_x [w_x c_x − binom(c_x,2)].
```
Starting at c=0, add each cheap row at a phase maximizing w_x−c_x; each bucket's marginal scores decrease by one, so this merges eight ordered lists optimally. Maximize the displayed expression over h, group sizes and the profile choices. Twice the answer is the exact maximum saving for the prescribed mixture. The other endpoint, maximum surcharge, is exactly 2 binom(a,2): only cheap/cheap pairs in one phase can surcharge, and putting every edit in one phase attains it.

## Pure transverse equality and its count

The mutual graph on b edited rows is K₅-free, so [Turán's theorem and equality case](https://doi.org/10.1017/S0963548316000110) bound its edges by T₄(b). The balanced blowup of any affine basis of four phases attains it, with the unique affine bit zero on its own point and one on the other three. There are 56 unordered affine bases. Conversely for b≥4, equality gives four nonempty Turán parts. Pick one representative from each part; they give an affine basis. If one representative is replaced by another member of its part, the three other bit equations have independent linear parts and uniquely determine its phase. Indeed the forms there are, in affine coordinates of the four points, one plus the corresponding barycentric coordinate, and any three of their linear parts are independent. The replaced vertex's covector is then also forced by its values on the affine basis.

Writing b=4d+s and n=q/8, for a fixed base mask there are exactly
```
56 binom(4,s) binom(n,d+1)^s binom(n,d)^(4−s)
```
choices attaining the pure transverse minimum for b≥4. At sufficiently large rank these are distinct named masks: the optimal partition is unique in a bounded-row neighborhood, and the star from an edited row to the unedited majority determines its nonzero form. For the partition assertion, distinct codimension-three fiber directions meet in dimension at most r−4, so their masks differ on Ω(q²) comparisons, whereas a bounded number of changed rows changes O(q) comparisons.

This complements the [56-bucket formulation](https://github.com/eliottcassidy2000/math/blob/446ae9a68aeec2e6609a7372376768c84da8ece6/research/additive_seam_mixed_edit_bands_exact_20261213.md), which keeps the entire offset interval for a given configuration, and the [fixed-slope endpoint result](https://github.com/eliottcassidy2000/math/blob/e636567d7fffc390a8878c27b533127c19ebc729/research/additive_seam_complete_mixed_edit_bands_20261213.md), which may change the mixture while preserving 3a+4b. This note fixes both a and b.

## Finite check

For b≤4 and a≤5, the compressed formula agrees with direct enumeration of every transverse multiset of the 56 types. The rows below are saving-pair counts as a ranges from zero through five.
```js
const pc=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const types=Array.from({length:56},(_,i)=>[Math.floor(i/7),1+i%7]);
const cross=([x,u],[y,v])=>pc((x^y)&u)&&pc((x^y)&v);
const C2=n=>n*(n-1)/2;
const cheap=(a,v)=>{v=v.slice();let z=C2(a);while(a--){let k=0;for(let j=1;j<8;j++)if(v[j]>v[k])k=j;z+=v[k]--;}return z};
const sums=b=>Array.from({length:1<<b.length},(_,mask)=>b.reduce((s,x,i)=>s+(mask>>i&1)*x,0));
function profiles(b){
 const z=sums(b),h=b.length,B=b.reduce((k,x)=>k+x,0);
 if(h===0)return [Array(8).fill(0)];
 if(h===1)return [[0,0,0,0,B,B,B,B]];
 if(h===2)return [z.flatMap(x=>[x,x]),z.filter((_,i)=>pc(i)).flatMap(x=>Array(4).fill(x))];
 if(h===3)return [z,z.filter((_,i)=>!pc(i)).flatMap(x=>[x,x])];
 return [[...b,...b.map(x=>B-x)]];
}
function reduced(a,b){
 if(!b)return cheap(a,Array(8).fill(0));
 let best=-Infinity;
 function go(U,remain,left) {
  if(!remain){let v=0;for(let i=0;i<U.length;i++)for(let j=0;j<i;j++)v+=U[i]*U[j];for(const p of profiles(U))best=Math.max(best,v+cheap(a,p));return;}
  if(!left)return;
  for(let s=1;s<=remain;s++)go([...U,s],remain-s,left-1);
 }
 go([],b,4);return best;
}
function bruteA(bs){
 const gains=Array(6).fill(0);
 function go(start,L,raw,W){
  if(L.length===bs){
   for(let a=0;a<gains.length;a++)gains[a]=Math.max(gains[a],raw+cheap(a,W));return;
  }
  for(let i=start;i<56;i++){
   const t=types[i],R=L.reduce((s,j)=>s+cross(t,types[j]),raw);
   const V=W.map((x,p)=>x+pc((p^t[0])&t[1]));go(i,[...L,i],R,V);
  }
 }
 go(0,[],0,Array(8).fill(0));return gains;
}
const expected=[[0,0,1,3,6,10],[0,1,3,6,10,14],[1,3,6,9,14,19],[3,6,9,13,18,24],[6,9,13,18,24,30]];
for(let b=0;b<=4;b++){
 const z=bruteA(b),v=z.map((_,a)=>reduced(a,b));
 if(String(z)!==String(v)||String(z)!==String(expected[b]))throw Error(JSON.stringify({b,z,v}));
 console.log({b,z});
}
```
