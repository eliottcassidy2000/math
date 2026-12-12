# Full Smith audit of antipodal flips: some need mod 64, but not the six-deck twins

This follows [Hardy's all-prime rank screen](https://github.com/eliottcassidy2000/math/commit/6f73f777746573f0ffd863890776f6aa0a722252) and the [equitable-pair spectral argument](https://github.com/eliottcassidy2000/math/commit/ab275c475a35715c134fc9041036c8db5074042f). The archive [deletion Gram study](https://github.com/eliottcassidy2000/math/blob/9e8eaaab33d515caeb41f3fb813a2aeb89446938/07-reflections/tournament-switching-coronal-second-moment-deletion-gram-and-join-law-codex-20260803.md) suggested checking the extension separately from its two diagonal blocks.

**Exact census for the old 14-vertex carousel template.** Of the 56 one-flip pairs with matching six-decks, the 14 already separated at a prime are exactly the 14 with different full integral Smith forms. The other **42 genuinely have identical integral Smith forms**, not just equal prime ranks. But among all 7,560 single antipodal flips, **333 are missed by ranks at all primes yet have different Smith forms**. The smallest detecting prime-power exponent among the 2,071 differing pairs has this distribution:
```
 exponent k     1     2    3    4    6
 pairs       1738   120   75  134    4
```
Detection at (p^k) here means different cardinalities of the kernels after reduction modulo (p^k), not an ambiguous use of the term rank over a ring.

For example on the plus list `5,0,6,3,6,5,3,0`, flip the pair corresponding to XOR 4. The nonunit nonzero invariant factors go from ((2,4,448)) to ((2,4,224)), with one free factor on both sides. Their 2-primary exponents are ((1,2,6)) and ((1,2,5)); the only odd factor is the same 7. The numbers of solutions to (Lz=0) modulo (2^k) agree through (k=5), and are (2^{15}) versus (2^{14}) at (k=6). This pair does **not** have matching six-decks. The spectrum equality follows from the same equitable-cell theorem that applies to all 7,560 flips.

## What the off-diagonal extension measures over a finite ring

Choose a unimodular basis adapted to the cell-constant lattice, which is primitive: within each cell use its indicator and all but one standard basis vector. In that basis the out-Laplacian is
```
[ B  C ]
[ 0  D ] .
```
An antipodal flip changes only (C). For any modulus (m) let (K=\ker D\) and let π be the projection to (\operatorname{coker}B) over ℤ/(m)ℤ. Then
```
|ker L| = |ker B| · |ker( π C : K → coker B )| .
```
Indeed for each (z\in K) the equation for the first component is (Bx=-Cz). It either has no solution or exactly |(\ker B)| solutions. Thus the arithmetic distinction only sees the extension, whereas the characteristic polynomial only sees the diagonal blocks. In the field case this reduces to the rank of the indicated map and gives Hardy's modular observer. Over prime powers, the Smith exponents (v_p(s_i)) give cardinality (p^{k+\sum_i\min(k,v_p(s_i))}) here, the initial (k) coming from the one zero factor. These counts recover the whole (p)-primary Smith profile.

## Exact replay

Use the constructors and six-deck search from [Hardy's code](https://github.com/eliottcassidy2000/math/commit/6f73f777746573f0ffd863890776f6aa0a722252), stopping just before `const D=deckFun(6)`. Append the following. Remove the indicated filter for the full 7,560 comparison. The routine uses only unimodular row and column operations and continues until each nonzero pivot divides the entire remaining block; that verifies the Smith divisibility chain, not just the order of the torsion part.

```js
function smith(A){
 const M=A.map(R=>R.map(BigInt)),n=M.length;
 const out=[],rs=(i,j)=>{[M[i],M[j]]=[M[j],M[i]];},cs=(i,j)=>{for(let r=0;r<n;r++)[M[r][i],M[r][j]]=[M[r][j],M[r][i]];};
 for(let k=0;k<n;k++){
   let x=-1,y=-1; for(let i=k;i<n&&x<0;i++)for(let j=k;j<n;j++)if(M[i][j]){x=i;y=j;break;}
   if(x<0)break;rs(k,x);cs(k,y);
   while(true){
     let restart=false;
     for(let i=k+1;i<n;i++)if(M[i][k]){let q=M[i][k]/M[k][k];for(let j=k;j<n;j++)M[i][j]-=q*M[k][j];
        if(M[i][k]){rs(i,k);restart=true;break;}}
     if(restart)continue;
     for(let j=k+1;j<n;j++)if(M[k][j]){let q=M[k][j]/M[k][k];for(let i=k;i<n;i++)M[i][j]-=q*M[i][k];
        if(M[k][j]){cs(j,k);restart=true;break;}}
     if(restart)continue;
     for(let i=k+1;i<n&&!restart;i++)for(let j=k+1;j<n;j++)if(M[i][j]%M[k][k]){
        for(let l=k;l<n;l++)M[k][l]+=M[i][l];restart=true;break;}
     if(!restart)break;
   }
   out.push(M[k][k]<0n?-M[k][k]:M[k][k]);
 }
 if(out.some((x,i)=>i&&x%out[i-1]))throw Error("chain");
 return out;
}
const D=deckFun(6),cache=new Map(),deck=s=>{const k=s.join("");if(!cache.has(k))cache.set(k,D(s));return cache.get(k);};
let total=0,changes=0,hidden=0,witness=[];const types={};
all([0,3,5,6],W=>{
  const P=smith(Lmat(3,W,C));
  for(const x of [1,2,4]){
   if(deck(W)!==deck(W.map(w=>w^x)))continue;
   total++;const Q=smith(Lmat(3,W,C,x));if(P.join()===Q.join())continue;
   changes++;const p=P.reduce((s,x)=>s*x,1n),q=Q.reduce((s,x)=>s*x,1n);
   const f=[...new Set([...factors(p),...factors(q)])];
   const v=(x,p)=>{p=BigInt(p);let j=0;while(x%p===0n){x/=p;j++;}return j;};
   let first=0;const by=[];
   for(const r of f){const a=P.map(x=>v(x,r)).filter(Boolean),b=Q.map(x=>v(x,r)).filter(Boolean);
    if(a.join()===b.join())continue;
    let k=1;while(a.reduce((s,x)=>s+Math.min(k,x),0)===b.reduce((s,x)=>s+Math.min(k,x),0))k++;
    if(!first||k<first)first=k;by.push([r,a,b,k]);}
   if(first>1)hidden++;
   types[first]=(types[first]||0)+1;
   if(first>1)witness.push([W.slice(),x,by,P.filter(x=>x>1n).map(String),Q.filter(x=>x>1n).map(String)]);
  }
});
console.log({total,changes,hidden,types,witness});
```
