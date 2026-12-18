# The first active polynomial moment changes the worst uniform stencil at depth fourteen

The [sharp moment cutoff](https://github.com/eliottcassidy2000/math/blob/ed85cadfdf6d63f5e4524b881a77a91bb88fb9ac/research/gilbreath-pascal-sharp-cell-moment-cutoff.md) gives a finite-box formula at depth k with both endpoints pinned. The [Legendre loss note](https://github.com/eliottcassidy2000/math/blob/fa717ba18565695a413461550ecf68b431a5023d/research/gilbreath-polynomial-moments-first-active-legendre-loss.md) evaluates the alternating vertex at the first active moment. Are we still maximizing at that vertex? Exact integer calculation says **yes through k=13 and no at k=14**. This is a synthetic uniform sampling chart, not a result on prime gaps.

Use unit gaps on [0,k] and r=k−1 pinned cell moments, starting with the mean. For the Pascal-box vertex b_j, fixed by signs with magnitudes binom(k−1,j), the squared gain is the common unpinned value binom(2k−2,k−1) minus the energy of its projection to polynomials of degree ≤k−1. Thus maximizing the gain means minimizing exact projected energy. At depth 14 the unique minimizer up to simultaneous sign is the alternating stencil with **both end signs flipped**. Its gain beats the alternating gain by exactly
`728062502411046480841844548673 / 34452203038852660665800720384`,
about 21.133. At depths 15 and 16 the unique optimum flips the first two and last two signs instead, with gains over alternating about 1295.385 and 3808.856. No all-depth diagram for the optimal signs is asserted.

## Replay without floating point

The coefficient of z^a in P_l(2z−1) is (−1)^(l−a) binom(l,a)binom(l+a,a). On [0,k], P_l(2x/k−1) has squared norm k/(2l+1). Multiply each integral over a unit gap by D=k^k k! to get integers. The projection loss is the sum of (2l+1) times the squared weighted integrals divided by kD². The code exhausts every vertex with one sign fixed to break the simultaneous sign symmetry.

```js
const C=(n,k)=>{let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;};
for(let k=2;k<=16;k++){
 let D=BigInt(k)**BigInt(k);
 for(let a=2;a<=k;a++)D*=BigInt(a);
 const W=Array.from({length:k},(_,l)=>Array.from({length:k},(_,j)=>{
   let u=0n;
   for(let a=0;a<=l;a++){
     const A=BigInt(a+1);
     u+=(-1n)**BigInt(l-a)*C(l,a)*C(l+a,a)
       *(BigInt(j+1)**A-BigInt(j)**A)*(D/(A*BigInt(k)**BigInt(a)));
   }
   return u*C(k-1,j);
 }));
 const vals=W.map(a=>a.reduce((s,x)=>s+x,0n));
 let best=null,mask=0,old=0,ties=0,alt=0n,gap=0n;
 for(let j=0;j<k;j++)if((k-1-j)%2)alt|=1n<<BigInt(j);
 for(let i=0;i<(1<<(k-1));i++){
   const m=i^(i>>1);
   if(i){const j=31-Math.clz32(m^old), sign=(m>>j&1)?-2n:2n;
     for(let l=0;l<k;l++)vals[l]+=sign*W[l][j];}
   const s=vals.reduce((a,v,l)=>a+BigInt(2*l+1)*v*v,0n);
   if(m===Number(alt))gap=s;
   if(best===null||s<best){best=s;mask=m;ties=1;}
   else if(s===best)ties++;
   old=m;
 }
 const expected=k<14?Number(alt):[2731,13654,27305][k-14];
 if(mask!==expected||ties!==1)throw Error([k,mask,ties]);
 if(k===14 && (gap-best)*34452203038852660665800720384n
     !== 728062502411046480841844548673n * BigInt(k)*D*D)throw Error("gap");
}
```

For scale, the alternating vertex loses the exact fraction (2k−1)!/k^(2k−1) of the unpinned squared gain, asymptotic to sqrt(πk)(4/e²)^k. This is therefore an **upper** bound on fractional loss of the optimized gain. Bounds on the worst stencil must distinguish a cheap feasible test from a proof that it is extremal; the change at depth 14 is already present with perfectly equal gaps and noiseless pinned data.
