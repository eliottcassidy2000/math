# Exactly repair the full cap-three left wall without changing its parity tape

Combine [Euler's extreme-tail code](https://github.com/eliottcassidy2000/math/blob/48313f720cc1c14693633711dee30e2f7c051bc4/research/gilbreath-extreme-suffix-wall-code.md), [Hadamard's fixed-parity window probabilities](https://github.com/eliottcassidy2000/math/blob/7aece1971a0c3f58ab03fff506435a2214bd450d/research/gilbreath-cap-three-fixed-parity-random-marks-exact-series-criterion.md), and the [fixed-fold interval repair](gilbreath-cap-three-parity-preserving-cap-two-repair.md). Moving the fold depth does not spoil the interval optimization. We can now compute **minimum edits for the entire wall**, not only for getting a specified fold below 3, and no stochastic assumptions are needed.

Let a be a finite or one-sided infinite word in {0,1,2,3}. A permitted edit switches the two symbols of one parity (0↔2 or 1↔3). An inner symbol is 1 or 2. Compute w, the Pascal transform of the input parity. Let f be the index of its first 1 (equivalently, the first odd input). If there is no 1, the only safe word on that parity tape is all-zero. Otherwise the first f symbols must be zero and symbol f must be 1. These edits are forced, since the first nonzero appears on the wall unaltered.

For j≥f, denote by b(j) the last index ≤j where w is one. Then the exact subsequent constraints are
```
Each interval I_j = [ j−b(j), j ] must contain an inner symbol.
```
The fixed symbol 1 at index f counts as a mark if it is inside the interval. This criterion covers arbitrary input mark patterns, not just a permanently extreme suffix.

## Proof of the predicate

The first all-even layer of the parity triangle on prefix 0,…,j has depth k=b(j)+1, by Newton forward-difference coefficients over F₂. The row at depth k−1 is all odd. If such a row contains a 3, its boundary either already starts at 3, or there is a first 3 following only ones. Then its first difference has a 2 following zeros; the 2 moves to the wall unaltered. Thus a safe prefix must have the entire all-odd row equal to 1. The new rightmost entry on that row is the apex of I_j; since its parity is odd, the extreme-window lemma makes it 1 iff there is an inner symbol in I_j.

Conversely use induction on prefixes, starting with 0^f1. If w_j=1, the all-odd layer of the new prefix has one entry, just the new apex. Otherwise k has not changed and the other entries on the all-odd layer all came from the already safe previous prefix. If the new apex is 1 the full layer is ones; everything thereafter is zero, and earlier left-wall checks were already decided. This proves sufficiency, including on every finite prefix of an infinite input.

## Optimization and independent certificate

After the forced prefix corrections never remove an inner symbol. Take the family of still-unhit I_j, and process them in increasing right endpoint order. If an interval is unhit, flip its right endpoint to the matching-parity inner digit. The intervals that triggered edits are mutually disjoint, even though the sequence of left endpoints need not be monotone: a later interval avoiding the previous chosen endpoint must start strictly to its right. They give the matching lower bound. So the optimum is the number of forced prefix corrections **plus the maximum disjoint packing in the residual interval family**. The same scan works on an infinite tape and optimizes each finite prefix separately.

The parity transform costs O(n log n) by the subset-XOR butterfly (Lucas parity), after which the scan is linear. More generally, assign nonnegative costs to converting later outer sites and impose multiplicity demands after accounting for any protected inner sites. This is an integral LP: the interval incidence matrix, after transposing, has consecutive ones in each column. In any square submatrix, consecutive row differences turn each column into a unit incidence column or into an arc with opposite signs, so the determinant is 0 or ±1 by expansion or the zero row sum across rows. Coordinate bounds preserve total unimodularity. It prices covers that tolerate specified subsequent mark erasures, provided mandatory boundary sites are protected: erasing the forced first 1 at f would destroy the wall irrespective of the cover.

## Exact check

Exhaust all cap-three words through length six against all same-parity replacements. This is a check of the independent proof, not a finite-prime argument.
```js
function safe(a){while(a.length){if(a[0]>1)return false;a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return true;}
function mark(x){return x===1||x===2;}
function pascal(a){let m=1;while(m<a.length)m*=2;const w=new Uint8Array(m);a.forEach((x,i)=>w[i]=x&1);for(let d=1;d<m;d*=2)for(let i=0;i<m;i+=2*d)for(let j=0;j<d;j++)w[i+d+j]^=w[i+j];return w;}
function repair(a){
 const v=a.slice(), w=pascal(a), picks=[], I=[];let f=a.findIndex(x=>x&1), j=0;
 for(;j<(f<0?a.length:f);j++)if(v[j]!==0){v[j]=0;picks.push(j);}
 if(f<0)return {v,picks,I};
 if(v[f]!==1){v[f]=1;picks.push(f);}
 let b=f,last=f;
 for(j=f+1;j<v.length;j++){if(mark(v[j]))last=j;if(w[j])b=j;
  if(last<j-b){I.push([j-b,j]);v[j]=v[j]&1?1:2;picks.push(j);last=j;}
 }
 return {v,picks,I};
}
for(let n=1;n<=6;n++)for(let t=0;t<4**n;t++){
 const a=Array.from({length:n},(_,i)=>t>>>(2*i)&3),{v,picks,I}=repair(a);
 let opt=n+1;
 for(let b=0;b<1<<n;b++){
  const z=a.map((x,i)=>b>>i&1?x^2:x), d=z.reduce((s,y,i)=>s+(y!==a[i]),0);
  if(d<opt&&safe(z))opt=d;
 }
 if(!safe(v)||opt!==picks.length||I.some(([l],i)=>i>0&&l<=I[i-1][1]))throw Error(JSON.stringify(a));
}
```

This solves a parity-preserving editing problem for all synthetic cap-three rows. It does not assert the true prime row reaches a cap-three handoff, nor that its actual marks already present will meet these constraints.
