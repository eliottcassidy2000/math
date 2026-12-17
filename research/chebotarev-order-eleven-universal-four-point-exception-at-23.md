# Characteristic 23 is the only order-eleven four-point exception

Extend the [marked four-point observation](https://github.com/eliottcassidy2000/math/blob/e3444bec4a053fa07d443f4245acc20c4a9c1768/research/chebotarev-order-eleven-four-point-mark-and-one-error-budget.md) from consecutive reads and two particular fields to arbitrary time slots and every characteristic other than 11. Work with orbits of order-eleven projective elements, and compare the eigenvalue ratios up to inversion. The four points are named by indices in Z/11. For a nonsplit projective element, the same calculation takes place after extension to the field splitting its eigenlines; its projective cross-ratios still lie in the original field. Nothing here extracts ordered points from unmarked factor degrees.

**Theorem.** In characteristic different from 11 and 23, *any* four distinct time slots determine the inverse class. In characteristic 23 the only ambiguous four-sets are the affine translates and dilates of {0,1,3,4} in Z/11, exactly 55 of the 330 four-sets. The ambiguity is equality of cross-ratios for distinct inverse classes, not merely a collision of their unmarked cyclic orders.

## Cyclotomic norm certificate

Translate or dilate the time slots; this changes the starting point or permutes primitive eigenvalue ratios. Reordering a shared quartet applies the same fractional-linear change to both cross-ratios and preserves equality. Thus it suffices to take four affine representatives (with orbit sizes 55, 110, 55, 110 in the table below). Fix a primitive complex 11th root ζ. The cross-ratio of ζ^i at the four marked exponents is N₁/D₁; for the other ratio ζ^k it is N_k/D_k. It suffices to take k=2,3,4,5, since inversion does not change the cross-ratio. The absolute norm in Q(ζ) of N₁D_k−N_kD₁, divided by 11⁶, is:
```
quartet       k=2   k=3   k=4   k=5
0,1,2,3        1     1     1     1
0,1,2,4        1     1     1     1
0,1,3,4        1    529   529    1
0,1,2,5        1     1     1     1
```
A collision on reduction requires the characteristic to divide the norm. Conversely in F₂₃ the two primitive eigenvalue ratios 3 and 4 actually collide at times 0,1,3,4. The same collision persists over its extensions. Thus the varying field does not introduce any further exceptional primes. The hypotheses on order and projective eigenlines exclude nonsemisimple order-eleven elements in characteristic 11.

## Distinct-time error budgets

If the field has characteristic neither 11 nor 23, two distinct classes can agree on at most three named times in any charts, and three agreements are always possible by sharp triple transitivity of PGL₂. Thus n distinct reports correct t arbitrary point replacements exactly when n≥2t+4 (provided n≤11). In characteristic 23 every six-set contains a bad quartet, but no five-set has all five of its quartets bad. This makes interclass maximum agreement exactly four on any set of at least six positions. For t≥1 the minimum fixed report count is therefore 2t+5, if that does not exceed 11; if larger, there is no such plan using distinct time slots from one orbit. For t=0 choose any of the 275 good quartets. There are precisely 187 five-sets containing no bad quartets; even those only supply distance two. This is a fixed-slot result, not a lower bound for adaptive choices.

## Exact replay

```js
const ix=x=>Array.from({length:11},(_,i)=>i).filter(i=>x>>i&1);
const sets=k=>Array.from({length:2048},(_,i)=>i).filter(i=>ix(i).length===k);
const mask=x=>x.reduce((s,i)=>s|(1<<i),0);
const aff=x=>new Set(Array.from({length:110},(_,i)=>
  mask(x.map(t=>(t*(1+(i%10))+Math.floor(i/10))%11))));
const R=[[0,1,2,3],[0,1,2,4],[0,1,3,4],[0,1,2,5]];
const union=new Set(R.flatMap(r=>[...aff(r)]));
if(union.size!==330||R.reduce((s,r)=>s+aff(r).size,0)!==330)throw "affine census";
const bad=aff(R[2]);
const q=s=>[...bad].filter(t=>(s&t)===t).length;
if(sets(5).filter(s=>q(s)===0).length!==187||sets(5).some(s=>q(s)===5)||
   sets(6).some(s=>q(s)===0))throw "slot census";
const e=i=>Array.from({length:11},(_,j)=>BigInt(+(i%11===j)));
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
function mul(a,b){const c=Array(11).fill(0n);
  for(let i=0;i<11;i++)for(let j=0;j<11;j++)c[(i+j)%11]+=a[i]*b[j];return c;}
function norm(x){
 const col=Array.from({length:10},(_,j)=>{
   const r=mul(e(j),x);return r.slice(0,10).map(z=>z-r[10]);});
 const a=col.map((_,i)=>col.map(c=>c[i]));let prev=1n,sign=1n;
 for(let j=0;j<9;j++){
   if(a[j][j]===0n){const k=a.findIndex((r,i)=>i>j&&r[j]!==0n);
     if(k<0)return 0n;[a[j],a[k]]=[a[k],a[j]];sign=-sign;}
   const p=a[j][j];
   for(let i=j+1;i<10;i++)for(let k=j+1;k<10;k++)
     a[i][k]=(p*a[i][k]-a[i][j]*a[j][k])/prev;
   for(let i=j+1;i<10;i++)a[i][j]=0n;
   prev=p;
 }
 return sign*a[9][9];
}
function frac(r,k){const [a,b,c,d]=r.map(x=>e(k*x));
 return [mul(sub(a,c),sub(b,d)),mul(sub(a,d),sub(b,c))];}
for(const r of R){const [N,D]=frac(r,1),out=[];
 for(let k=2;k<=5;k++){const [n,d]=frac(r,k);
   out.push(String(norm(sub(mul(N,d),mul(n,D)))/(11n**6n)));}
 console.log(r,out);
}
```

The determinant is the multiplication norm in the power basis with ζ¹⁰=−(1+ζ+…+ζ⁹). This checks the exceptional prime without scanning a list of finite fields.
