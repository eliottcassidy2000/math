# A forced named quota for fourteen quarter-phase product owners

The [14-site quarter-phase code](https://github.com/eliottcassidy2000/math/blob/e2fd037384c155dcf75d57ecb62c72c52a481fa8/research/collatz-quarter-phase-optimal-fourteen-physical-cell-joint-decode.md) reuses products. The [affine factor census](https://github.com/eliottcassidy2000/math/blob/5c184a364a7340196798a0052304549341e5ca9f/research/heraclitus_collatz_quarter_phase_distinct_affine_factor_cut_20261216.md) proves that fourteen distinct products do not work within that menu. For unrestricted product owners there is an exact **necessary quota** isolating the arithmetic alternatives, and a fourteen-product code in the relaxation in which factorability is dropped.

**Quota.** Charge a product by the weights (1,2,1,1,2,1,1,2,2,1) on the scale pairs that it separates. The required charge is 42 because each of the ten scale pairs needs at least three distinct owners. The only price-four strips in the whole square are at y=5546 (scales 4 and 8) and y=7611 (scales 7 and 8), in the normalization y≈4P/N. Every product with price at least three that hits scale 0 is in one of the strips y=7544 or y=7708, both of price three. This is a divisibility census using the aperture y≤8555 and the fact that one product can hit only scales whose coefficients divide the same y, for sufficiently large N.

Let E be the number of bought price-four products and H the number of price-three products hitting scale 0. With exactly fourteen owners one has **E+H≥3**. More precisely, if d_i is the number of separations at scale i and c(P) is the price of P, then
```
 E = sum_i w_i(d_i−3) + sum_(P:c(P)<3) (3−c(P)).
```
Each scale-0 hit not counted in H spends at least one unit on the right, proving the quota. Thus if no exceptional product is used, one of the two named scale-0 strips must contain a *second independently faultable product*. If the only high-price scale-0 products available are the affine menu's two, an exceptional product is necessary. This is a quota on products, not factorizations.

**The decoder does not force a fifteenth virtual product.** Keep the old fourteen-row signature and move repeats by integer shifts +1,+2 inside their original strips (see replay). Positive offsets of size at most two preserve those rows on both rails: at each named repeated wrap, the interval from the exact product to the first upper threshold has length at least 94, and all nonendpoint thresholds are separated by order N. The shifted products are distinct and have the same exact distance-three code, meeting E=0 and H=3. The unresolved question is whether one can realize them, or another matching signature, as products of two coordinates in the original square. The replay checks integer products and does not claim such a factorization.

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
let high=[],zero=[];
for(let y=1;y<=8555;y++){
 let I=a.map((v,i)=>y%v===0?i:-1).filter(i=>i>=0);
 let c=I.reduce((s,i)=>s+w[i],0);
 if(c===4)high.push([y,I]); if(c>4)throw Error('price');
 if(c>=3&&I.includes(0))zero.push(y);
}
if(JSON.stringify(high)!=='[[5546,[4,8]],[7611,[7,8]]]'||zero.join()!=='7544,7708')
 throw Error('quota');
const Y=[6768,7316,7316,7316,7488,7488,7544,7708,7708,8256,3612,7224,3864,2392];
const D=[0,0,1,2,0,1,0,0,1,0,0,0,0,0];
for(const [r,j] of [[297n,4915n],[1227n,1229n]]){
 const T=10000n,N=(6144n*2124n*T+j)*(6144n*T+1n);
 const M=a.map(x=>BigInt(x)).map(x=>(x*N-(x*j-4n*r+6144n)%6144n)/4n);
 const P=Y.map((y,i)=>BigInt(y)/4n*N+BigInt(D[i]));
 if(new Set(P).size!==14||P.some(p=>p>=145n*M[8]))throw Error('distinct/aperture');
 const C=[...M,...M.map(m=>m+12n)].map(m=>P.map(p=>Number(p/m%2n)));
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)
  if(C[i].reduce((s,x,k)=>s+(x^C[j][k]),0)<3)throw Error('distance');
}
```
