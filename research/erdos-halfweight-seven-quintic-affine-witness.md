# A pure quintic Boolean sign at half-weight seven

The odd quintic candidates left by [shifted face tests](https://github.com/eliottcassidy2000/math/blob/24dd7ac333f4a25b9fedf2c0fed39de349c4f9c2/research/littlewood-shifted-two-adic-face-higher-boolean-gauge-cutoffs.md) were 7 and 15. **Half-weight 7 exists.** This is not a downgrade of the known top-layer halving.

Use fourteen labels F_13 plus one distinguished infinity. On seven-subsets not containing infinity, take the orbits under all affine maps x↦ax+b on F_13. There are fourteen such orbits; name them by their least ordinary binary masks (bits 0 through 12 are the field elements). The mask list and witness signs are:
```
mask   127 191 223 239 319 351 367 375 381 431 443 471 607 623
sign     +   +   -   -   -   +   +   -   +   +   -   +   -   -
```
Use the opposite sign on each complementary subset containing infinity. Every site has 25 opposite-sign and 24 same-sign neighbors in the Johnson graph J(14,7); the replay verifies every site. Thus the Laplacian acts by 50, the pure fifth eigenvalue 5(15−5). The layer eigenvalues are distinct for 0≤j≤7, so no other layer is present. The same quotient has exactly three Boolean solutions up to overall sign **within this affine-invariant, complement-odd class**. No claim is made about equivalence under arbitrary relabeling or about half-weight fifteen.

The construction searches 14 orbit signs instead of 3432 individual signs. The distinguished point is not a dummy coordinate: it chooses the complementary chart, while the affine group acts on the other thirteen labels.

```js
const R=[127,191,223,239,319,351,367,375,381,431,443,471,607,623];
const S=[1,1,-1,-1,-1,1,1,-1,1,1,-1,1,-1,-1];
const seq=n=>Array.from({length:n},(_,i)=>i), U=(1<<14)-1,H=1<<13;
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const X=seq(1<<14).filter(x=>pop(x)===7);
const T=new Int8Array(1<<14);
const maps=[];
for(let a=1;a<13;a++)for(let b=0;b<13;b++)maps.push(seq(13).map(i=>(a*i+b)%13));
function canon(x){
 let z=U;
 for(const p of maps){
  let y=0;
  for(let i=0;i<13;i++)if(x>>i&1)y|=1<<p[i];
  z=Math.min(z,y);
 }
 return z;
}
for(const x of X)if(!(x&H)){
 const i=R.indexOf(canon(x));
 if(i<0)throw Error("missing affine orbit");
 T[x]=i+1;T[U^x]=-(i+1);
}
const value=(x,s)=>Math.sign(T[x])*s[Math.abs(T[x])-1];
function neighbors(x,fn){
 for(let i=0;i<14;i++)if(x>>i&1)
  for(let j=0;j<14;j++)if(!(x>>j&1))fn(x^(1<<i)^(1<<j));
}
if(X.length!==3432)throw Error("slice");
for(const x of X){
 let cross=0; neighbors(x,y=>{if(value(x,S)!==value(y,S))cross++});
 if(cross!==25)throw Error("not quintic: "+x);
}
const M=R.map((x,i)=>{
 const r=seq(14).map(j=>+(i===j));
 neighbors(x,y=>{r[Math.abs(T[y])-1]+=Math.sign(T[y])});
 return r;
});
const solutions=[];
for(let a=0;a<8192;a++){
 const s=[1,...seq(13).map(i=>(a>>i&1)?-1:1)];
 if(M.every(r=>r.reduce((z,v,i)=>z+v*s[i],0)===0))solutions.push(a);
}
if(solutions.join()!=="2221,2262,6734")throw Error("affine census");
```
